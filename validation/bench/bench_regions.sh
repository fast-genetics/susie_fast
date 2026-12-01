#!/bin/bash
# Whole pipeline against the number of regions: the stock pipeline (stock_pipeline.R) and
# susie_fast finemap on the first N regions of one list.
# Usage: bench_regions.sh <regions.tsv> <panel prefix with {chr}> <"N1 N2 ..."> <"stock N1 N2 ..."> 
#   the second list says for which N the stock pipeline is run (it is the slow one)
# Environment: OUT, WORK, COLS, N_SCALE, SUSIE_FAST, PLINK2, RSCRIPT, TABIX, FAST_REPS, THREADS ("1 4"), FAST_COLS
#   FAST_COLS: the column options of susie_fast for this table (--chr-col ... --n-col ...)
set -uo pipefail
REG=$1; PANEL=$2; NS=$3; STOCK_NS=$4
: "${OUT:?}" "${WORK:?}" "${FAST_COLS:?}"
SF=${SUSIE_FAST:-susie_fast}; RS=${RSCRIPT:-Rscript}; REPS=${FAST_REPS:-3}; THREADS=${THREADS:-"1 4"}
HERE=$(cd "$(dirname "$0")" && pwd)
W=$WORK/regions; mkdir -p "$W" "$OUT/regions"
T=$OUT/timings_regions.tsv
[ -f "$T" ] || printf "n_regions\tprogram\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\texit\n" > "$T"
for n in $NS; do
  head -n $((n + 1)) "$REG" > "$W/regions_$n.tsv"
  for t in $THREADS; do
    for mode in default exact; do
      flags=(); [ $mode = exact ] && flags=(--exact)
      for r in $(seq 1 "$REPS"); do
        /usr/bin/time -o "$W/t" -f "%e\t%U\t%S\t%M" "$SF" finemap --regions "$W/regions_$n.tsv" --bfile "$PANEL" $FAST_COLS --all-variants "${flags[@]}" --threads "$t" --out "$OUT/regions/${TAG:-}fast_${mode}_n${n}_t$t" > "$W/fast.log" 2>&1; rc=$?
        printf "${TAG:-}%s\tsusie_fast_%s\t%s\t%s\t%s\t%s\n" "$n" "$mode" "$t" "$r" "$(tail -1 "$W/t")" "$rc" >> "$T"
      done
    done
  done
done
for n in $STOCK_NS; do
  /usr/bin/time -o "$W/t" -f "%e\t%U\t%S\t%M" "$RS" "$HERE/stock_pipeline.R" "$W/regions_$n.tsv" "$PANEL" "$OUT/regions/${TAG:-}stock_n$n" "$W/stock_tmp" > "$W/stock.log" 2>&1; rc=$?     # 137: killed, out of memory
  printf "${TAG:-}%s\tstock\t1\t1\t%s\t%s\n" "$n" "$(tail -1 "$W/t")" "$rc" >> "$T"
  tail -1 "$W/stock.log"
  # the exact mode must give the stock result; the improved mode is compared with the exact mode
  { echo "== $(basename "$REG") n=$n: stock against susie_fast --exact"; "$RS" "$HERE/compare_pipeline.R" "$OUT/regions/${TAG:-}stock_n$n" "$OUT/regions/${TAG:-}fast_exact_n${n}_t1"; } >> "$OUT/compare_regions.txt" 2>&1
done
