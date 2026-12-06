#!/bin/bash
# Run the row ladder: every task at 1,000 to 100,000,000 rows, with base R
# and with blockqr, on one thread and on all cores. Each run is its own
# process with a time limit. Once a task fails at some size (time limit or
# out of memory) for one implementation, its larger sizes are skipped.
# Linux (needs GNU timeout).
#
# Usage: bash inst/bench/run_ladder.sh <outdir> [timeout_sec] [max_rows]
#   TASKS="lm qr" and THREADS="1" in the environment restrict the grid.
out=${1:?usage: run_ladder.sh <outdir> [timeout_sec] [max_rows]}
lim=${2:-1800}
max=${3:-100000000}
tasks=${TASKS:-"filter acf scale cor qr lm glm dist"}
thrs=${THREADS:-"1 all"}
mkdir -p "$out"
here=$(dirname "$0")
for th in $thrs; do
  for task in $tasks; do
    for impl in blockqr base; do
      for n in 1000 10000 100000 1000000 10000000 100000000; do
        [ "$n" -gt "$max" ] && break
        # dist() returns rows^2 / 2 distances: 40 GB at 100,000 rows and
        # 4 TB at 1,000,000
        if [ "$task" = dist ] && [ "$n" -gt 100000 ]; then
          echo "$task $n $impl $th too_large" >> "$out/status.txt"; continue
        fi
        if [ "$th" = 1 ]; then
          OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout "$lim" \
            Rscript "$here/bench_ladder.R" "$task" "$n" "$impl" "$th" "$out" \
            >> "$out/log.txt" 2>&1
        else
          timeout "$lim" \
            Rscript "$here/bench_ladder.R" "$task" "$n" "$impl" "$th" "$out" \
            >> "$out/log.txt" 2>&1
        fi
        st=$?
        case $st in
          0) s=ok ;;
          124) s=time_limit ;;
          *) s=failed_$st ;;
        esac
        echo "$task $n $impl $th $s" >> "$out/status.txt"
        [ "$st" -ne 0 ] && break
      done
    done
  done
done
echo done >> "$out/status.txt"
