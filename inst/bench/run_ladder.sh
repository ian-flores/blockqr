#!/bin/bash
# Run the row ladder: every task at 1,000 to 100,000,000 rows, with base R
# and with blockqr, on one thread and on all cores. At each size the two
# are timed in one process, in alternating rounds (bench_ladder.R), so
# that load on the machine falls on both alike. Each process has a time
# limit. Once an implementation fails at some size (time limit or out of
# memory), its larger sizes are skipped and the other is timed alone.
# Needs timeout (GNU coreutils; gtimeout is used if that is its name).
#
# Usage: bash inst/bench/run_ladder.sh <outdir> [timeout_sec] [max_rows] [copy_to]
#   copy_to: a directory or a gs:// path. The output is copied there after
#     every rung, so that a run on a temporary machine cannot lose it.
#   In the environment:
#   TASKS="lm qr" and THREADS="1" restrict the grid.
#   SKIP="qr:100000000 glm:100000000" (the default) lists rungs not to
#     try, recorded as not_run: those two ran out of memory or time on a
#     251 GB server. On a smaller machine, list what does not fit in
#     memory, for example on 16 GB:
#     SKIP="cor:10000000 qr:10000000 lm:10000000 glm:10000000
#           cor:100000000 qr:100000000 lm:100000000 glm:100000000
#           scale:100000000 acf:100000000 dist:100000"
out=${1:?usage: run_ladder.sh <outdir> [timeout_sec] [max_rows] [copy_to]}
lim=${2:-1800}
max=${3:-100000000}
dest=${4:-}
tasks=${TASKS:-"filter acf scale cor qr lm glm dist"}
thrs=${THREADS:-"1 all"}
skip=${SKIP-"qr:100000000 glm:100000000"}
mkdir -p "$out"
here=$(dirname "$0")
tmo=$(command -v timeout || command -v gtimeout) ||
  { echo "run_ladder.sh: needs timeout (GNU coreutils)" >&2; exit 1; }
# timing rounds stop early enough to leave the limit for the data and
# for one more run
budget=$((lim * 2 / 3))

copy_out() {
  [ -z "$dest" ] && return 0
  case $dest in
    gs://*) gcloud storage rsync -r "$out" "$dest" >> "$out/copy.log" 2>&1 ||
              gsutil -q -m rsync -r "$out" "$dest" >> "$out/copy.log" 2>&1 ;;
    *) mkdir -p "$dest" && cp -R "$out"/. "$dest"/ >> "$out/copy.log" 2>&1 ;;
  esac || echo "copy to $dest failed at $(date)" >> "$out/copy.log"
}

# the machine and how busy it is
{
  uname -srm
  if [ "$(uname)" = Darwin ]; then
    sysctl -n machdep.cpu.brand_string; sysctl -n hw.ncpu; sysctl -n hw.memsize
  else
    grep -m1 "model name" /proc/cpuinfo; nproc; grep MemTotal /proc/meminfo
  fi
  Rscript -e 'cat(R.version.string, "\n", extSoftVersion()[["BLAS"]], "\n")'
  echo "start: $(date)"; uptime
} > "$out/machine.txt" 2>&1

# run one process; echo its status word
rung() {  # task n impl th
  if [ "$4" = 1 ]; then
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$tmo" "$lim" \
      Rscript "$here/bench_ladder.R" "$1" "$2" "$3" "$4" "$out" "$budget" \
      >> "$out/log.txt" 2>&1
  else
    "$tmo" "$lim" \
      Rscript "$here/bench_ladder.R" "$1" "$2" "$3" "$4" "$out" "$budget" \
      >> "$out/log.txt" 2>&1
  fi
  case $? in
    0) echo ok ;;
    124) echo time_limit ;;
    *) echo "failed_$?" ;;
  esac
}

for th in $thrs; do
  for task in $tasks; do
    ok_base=1; ok_blockqr=1
    for n in 1000 10000 100000 1000000 10000000 100000000; do
      [ "$n" -gt "$max" ] && break
      [ $ok_base = 0 ] && [ $ok_blockqr = 0 ] && break
      # dist() returns rows^2 / 2 distances: 40 GB at 100,000 rows and
      # 4 TB at 1,000,000
      if [ "$task" = dist ] && [ "$n" -gt 100000 ]; then
        for impl in blockqr base; do
          echo "$task $n $impl $th too_large" >> "$out/status.txt"
        done
        continue
      fi
      case " $skip " in *" $task:$n "*)
        for impl in blockqr base; do
          echo "$task $n $impl $th not_run" >> "$out/status.txt"
        done
        continue ;;
      esac
      if [ $ok_base = 1 ] && [ $ok_blockqr = 1 ]; then
        s=$(rung "$task" "$n" both "$th")
        if [ "$s" = ok ]; then
          echo "$task $n blockqr $th ok" >> "$out/status.txt"
          echo "$task $n base $th ok" >> "$out/status.txt"
          copy_out; continue
        fi
        # one of the two failed: time each alone to learn which. Results
        # from the rounds that finished are replaced.
        rm -f "$out/${task}__${n}__"*"__$th.rds"
      fi
      for impl in blockqr base; do
        eval "alive=\$ok_$impl"
        [ "$alive" = 0 ] && continue
        s=$(rung "$task" "$n" "$impl" "$th")
        echo "$task $n $impl $th $s" >> "$out/status.txt"
        [ "$s" != ok ] && eval "ok_$impl=0"
      done
      copy_out
    done
  done
done
{ echo "end: $(date)"; uptime; } >> "$out/machine.txt"
echo done >> "$out/status.txt"
copy_out
