#!/bin/bash
# LD matrix of one fixed set of variants against panels of growing sample size:
# plink2 --r-unphased against susie_fast ld, one thread each.
# Usage: bench_ld_panel.sh <panel prefix (all samples)> <chr> <start> <end> <sizes, e.g. "100 250 500"> <copies, e.g. "4 16">
#   sizes:  subsets of the first N founders of the panel
#   copies: the whole panel repeated K times (not real data: the same people K times, to see
#           how the time grows towards the size of a biobank panel)
# Environment: OUT, WORK, SUSIE_FAST, PLINK2, FAST_REPS as in bench_region.sh.
set -uo pipefail
PANEL=$1; CHR=$2; START=$3; END=$4; SIZES=$5; COPIES=${6:-}
: "${OUT:?}" "${WORK:?}"
SF=${SUSIE_FAST:-susie_fast}; P2=${PLINK2:-plink2}; REPS=${FAST_REPS:-3}
W=$WORK/ldpanel; mkdir -p "$W" "$OUT"
T=$OUT/timings_ld_panel.tsv
[ -f "$T" ] || printf "panel\tsamples\tfounders\tvariants\tstep\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tld_identical\n" > "$T"
# the window with all samples, common variants only (so that they vary in every subset)
$P2 --bfile "$PANEL" --chr "$CHR" --from-bp "$START" --to-bp "$END" --maf 0.05 --make-bed --out "$W/win" --threads 4 > /dev/null
awk '$3 == 0 && $4 == 0 {print $1 "\t" $2}' "$W/win.fam" > "$W/founders.txt"
one () {   # one <name> <fileset>
  local name=$1 b=$2 r
  local ns=$(wc -l < "$b.fam") nf=$(awk '$3 == 0 && $4 == 0' "$b.fam" | wc -l)
  for r in $(seq 1 "$REPS"); do
    /usr/bin/time -o "$W/t1" -f "%e\t%U\t%S\t%M" "$P2" --bfile "$b" --maf 0.01 --r-unphased square bin4 ref-based --threads 1 --out "$W/p" > /dev/null 2>&1
    /usr/bin/time -o "$W/t2" -f "%e\t%U\t%S\t%M" "$SF" ld --bfile "$b" --region "$CHR:$START-$END" --maf 0.01 --threads 1 --out "$W/f" > /dev/null 2>&1
    local same=$( [ "$(md5sum < "$W/p.unphased.vcor1.bin")" = "$(md5sum < "$W/f.ld.f32")" ] && echo yes || echo NO )
    local nv=$(wc -l < "$W/f.ld.vars")
    printf "%s\t%s\t%s\t%s\tplink2_ld\t%s\t%s\t%s\n" "$name" "$ns" "$nf" "$nv" "$r" "$(tail -1 "$W/t1")" "$same" >> "$T"
    printf "%s\t%s\t%s\t%s\tfast_ld\t%s\t%s\t%s\n" "$name" "$ns" "$nf" "$nv" "$r" "$(tail -1 "$W/t2")" "$same" >> "$T"
  done
  rm -f "$W/p.unphased.vcor1.bin" "$W/f.ld.f32"
}
for n in $SIZES; do
  head -n "$n" "$W/founders.txt" > "$W/keep_$n.txt"
  $P2 --bfile "$W/win" --keep "$W/keep_$n.txt" --make-bed --out "$W/sub_$n" --threads 4 > /dev/null
  one "first_$n" "$W/sub_$n"; rm -f "$W/sub_$n".*
done
one all "$W/win"
for k in $COPIES; do
  # K copies of every person: the .bed is variant-major, so the samples are appended with a merge
  : > "$W/merge.txt"
  for i in $(seq 2 "$k"); do
    awk -v i="$i" '{print $1 "_c" i, $2 "_c" i, ($3 == 0 ? 0 : $3 "_c" i), ($4 == 0 ? 0 : $4 "_c" i), $5, $6}' "$W/win.fam" > "$W/copy$i.fam"
    cp "$W/win.bed" "$W/copy$i.bed"; cp "$W/win.bim" "$W/copy$i.bim"; echo "$W/copy$i" >> "$W/merge.txt"
  done
  $P2 --bfile "$W/win" --pmerge-list "$W/merge.txt" bfile --make-bed --out "$W/x$k" --threads 4 > "$W/merge.log" 2>&1 || { echo "merge of $k copies failed"; tail -3 "$W/merge.log"; continue; }
  one "copies_$k" "$W/x$k"; rm -f "$W"/copy*.* "$W/x$k".* "$W"/x$k-merge.*
done
rm -rf "$W"
