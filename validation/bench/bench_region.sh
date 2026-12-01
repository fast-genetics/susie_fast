#!/bin/bash
# Benchmark one region: stock (plink2 LD + susieR::susie_rss) against susie_fast (ld + fit),
# same inputs, and check that the results are the same.
# Usage: bench_region.sh <label> <sumstats.tsv.gz> <chr> <start> <end> <phenotype or NA> <panel prefix> [name=value ...]
#   name=value are susie_rss() arguments (L=20, refine=TRUE, ...), given to both programs.
# Environment:
#   OUT          results directory (timings.tsv and info.tsv are appended to)
#   WORK         scratch directory on a local disk (the LD matrices are written here and removed)
#   COLS N_SCALE column names of the summary statistics, as in docs/VALIDATION.md
#   SUSIE_FAST   the binary; PLINK2, RSCRIPT, TABIX the stock programs
#   STOCK_REPS (1) FAST_REPS (3) repeats; STOCK_TIMEOUT (seconds, 14400); MEMCAP (e.g. 12G, off if empty)
#   FROM_R_MAX_P largest region for which susie_fast is also called from R (14000)
#   THREADS      thread counts for susie_fast fit, default "1"; SKIP_STOCK=1 leaves the stock fit out
#   OPENBLAS_LIB OPENBLAS_THREADS  also run stock susieR with this libopenblas.so preloaded
# Every timed step gives one row in timings.tsv: label, step, repeat, wall s, user s, system s, peak memory kB, exit status.
set -uo pipefail
LABEL=$1; SS=$2; CHR=$3; START=$4; END=$5; PHENO=$6; PANEL=$7; shift 7
HERE=$(cd "$(dirname "$0")" && pwd)
: "${OUT:?}" "${WORK:?}"
SF=${SUSIE_FAST:-susie_fast}; P2=${PLINK2:-plink2}; RS=${RSCRIPT:-Rscript}
SREPS=${STOCK_REPS:-1}; FREPS=${FAST_REPS:-3}; TO=${STOCK_TIMEOUT:-14400}; THREADS=${THREADS:-1}
W=$WORK/$LABEL; mkdir -p "$W" "$OUT"
[ -f "$OUT/timings.tsv" ] || printf "label\tstep\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\texit\n" > "$OUT/timings.tsv"
cap=(); [ -n "${MEMCAP:-}" ] && cap=(systemd-run --user --scope -q -p MemoryMax=$MEMCAP -p MemorySwapMax=0)
tm () {   # tm <step> <rep> <command ...>
  local step=$1 rep=$2 rc; shift 2
  "${cap[@]}" /usr/bin/time -o "$W/time.txt" -f "%e\t%U\t%S\t%M" "$@" > "$W/$step.log" 2>&1; rc=$?
  printf "%s\t%s\t%s\t%s\t%s\n" "$LABEL" "$step" "$rep" "$(tail -1 "$W/time.txt")" "$rc" >> "$OUT/timings.tsv"
  return $rc
}
# susie_rss arguments -> susie_fast options
fast_opts=()
for kv in "$@"; do k=${kv%%=*}; v=${kv#*=}; fast_opts+=("--${k//_/-}" "$(echo "$v" | tr 'A-Z' 'a-z')"); done

# 1. inputs (not timed): matching, then the LD matrix of plink2, then z in matrix order
$RS "$HERE/prep_region.R" "$SS" "$CHR" "$START" "$END" "$PHENO" "$PANEL" "$W" || exit 1
for r in $(seq 1 "$FREPS"); do
  tm plink2_ld "$r" "$P2" --bfile "$PANEL" --extract "$W/keep.txt" --maf 0.01 --r-unphased square bin4 ref-based --threads 1 --out "$W/ld"
  tm fast_ld "$r" "$SF" ld --bfile "$PANEL" --variants "$W/keep.txt" --region "$CHR:$START-$END" --maf 0.01 --threads 1 --out "$W/fast"
done
ld_same=$( [ "$(md5sum < "$W/ld.unphased.vcor1.bin")" = "$(md5sum < "$W/fast.ld.f32")" ] && echo yes || echo NO )
rm -f "$W/fast.ld.f32"
$RS "$HERE/make_z.R" "$W" "${N_SCALE:-1}"
N=$(cat "$W/n.txt"); P=$(($(wc -l < "$W/z.tsv") - 1))

# 2. the fit
for t in $THREADS; do
  for r in $(seq 1 "$FREPS"); do
    tm fast_fit_t$t "$r" "$SF" fit --sumstats "$W/z.tsv" --ld "$W/ld.unphased.vcor1.bin" --ld-format f32 --n "$N" --threads "$t" --out "$W/fast_t$t" "${fast_opts[@]}"
  done
done
# the exact mode once: the fit is the same code, only the coverage column of the sets differs
tm fast_fit_exact 1 "$SF" fit --exact --sumstats "$W/z.tsv" --ld "$W/ld.unphased.vcor1.bin" --ld-format f32 --n "$N" --threads 1 --out "$W/fast_exact" "${fast_opts[@]}"
if [ "$P" -le "${FROM_R_MAX_P:-14000}" ]; then      # above this the matrix as doubles does not fit the scratch disk
  for r in $(seq 1 "$FREPS"); do
    tm fast_from_r "$r" env SUSIE_FAST_BIN="$SF" "$RS" "$HERE/fast_from_r.R" "$W" "$W/from_r" "$@"
  done
fi
if [ "${SKIP_STOCK:-0}" != 1 ]; then
  for r in $(seq 1 "$SREPS"); do
    rm -f "$W/stock.info.tsv" "$W/stock.pip.tsv" "$W/stock.cs.tsv"
    tm stock_fit "$r" timeout "$TO" "$RS" "$HERE/stock_fit.R" "$W" "$W/stock" "$@"
  done
fi
# stock susieR on an optimised BLAS (OPENBLAS_LIB = path of libopenblas.so, preloaded), per thread count
if [ -n "${OPENBLAS_LIB:-}" ]; then
  for t in ${OPENBLAS_THREADS:-1}; do
    tm stock_fit_openblas_t$t 1 env LD_PRELOAD="$OPENBLAS_LIB" OPENBLAS_NUM_THREADS="$t" timeout "$TO" "$RS" "$HERE/stock_fit.R" "$W" "$W/stock_openblas_t$t" "$@"
  done
fi
# 3. same result?
$RS "$HERE/compare_region.R" "$W" "$LABEL" "$P" "$N" "$ld_same" "$*" "$OUT/info.tsv"
rm -f "$W"/ld.unphased.vcor1.bin "$W"/*.log
