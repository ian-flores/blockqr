#!/bin/bash
# Run the large-scale grid: every case with base R and blockqr in separate
# processes under /usr/bin/time (peak RSS) and a time limit.
# Usage: bash inst/bench/run_scale.sh <outdir> [timeout_sec]
out=${1:-scale-out}; lim=${2:-1500}
mkdir -p "$out"
here=$(dirname "$0")
cases=${CASES:-"cor_1e5_1000 cor_1e6_200 cor_2e4_5000 pcor_1e5_500 pcor_2e4_2000
dist_2e4_100 dist_3e4_500 dist_7e4_20 mdist_3e4_50 bdist_5e4_200
scale_1e7_50 scale_1e6_1000 acf_1e8_1000 acf_1e7_10000
filter_1e8_101 filter_1e7_1001 qr_1e5_2000 lm_1e6_500"}
for c in $cases; do
  for impl in blockqr base; do
    /usr/bin/time -f "%M" -o "$out/${c}__${impl}.rss.tmp" timeout "$lim" \
      Rscript "$here/bench_scale.R" "$c" "$impl" "$out" >> "$out/log.txt" 2>&1
    st=$?
    echo "$c $impl exit=$st rss_kb=$(tail -1 "$out/${c}__${impl}.rss.tmp" 2>/dev/null)" >> "$out/status.txt"
  done
done
