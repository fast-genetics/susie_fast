#!/bin/bash
# The LD engine against plink2 on synthetic panels that reach every branch: sample counts that
# are not multiples of 4 or 64, no / some / very many missing calls, non-founders, and each CPU
# code path. Every matrix must equal plink2's byte for byte.
# Usage: 02_ld_vs_plink2.sh <work dir>      (needs plink2 and susie_fast on the PATH, or PLINK2 / SUSIE_FAST_BIN)
set -euo pipefail
W=$1; mkdir -p "$W"; cd "$W"
P=${PLINK2:-plink2}; S=${SUSIE_FAST_BIN:-susie_fast}
fail=0; n=0
check () {  # name, plink2 fileset, maf
  local name=$1 bfile=$2 maf=$3
  $P --bfile $bfile --maf $maf --r-unphased square bin4 ref-based --out ref_$name --threads 2 > /dev/null 2>&1
  for simd in 1 2 3; do
    SUSIE_FAST_SIMD=$simd $S ld --bfile $bfile --region 1:0-100000000 --maf $maf --out new_$name --threads 2 2> /dev/null
    n=$((n+1))
    if cmp -s ref_$name.unphased.vcor1.bin new_$name.ld.f32 && cmp -s ref_$name.unphased.vcor1.bin.vars new_$name.ld.vars; then :; else
      echo "MISMATCH $name maf=$maf simd=$simd"; fail=$((fail+1)); fi
  done
}
i=0
for spec in "3 40 0" "5 300 0.02" "63 200 0" "64 200 0.01" "65 500 0.05" "127 400 0.3" "503 800 0" "1000 600 0.004" "2504 500 0.002" "4099 400 0.3" "11863 300 0.003" "11863 150 0.12" "20000 120 0.06"; do
  set -- $spec; i=$((i+1))
  $P --dummy $1 $2 $3 --seed $i --make-bed --out panel_$i > /dev/null 2>&1
  check n${1}_m${2}_miss$3 panel_$i 0.01
  check n${1}_m${2}_miss${3}_maf0 panel_$i 0
done
# non-founders: give a third of the samples parents; plink2 then leaves them out of LD
$P --bfile panel_8 --write-samples --out ids > /dev/null 2>&1
awk 'NR>1 && NR%3==0 {print $1"\t"$2"\tper1\tper2"}' ids.id > parents.txt
$P --bfile panel_8 --update-parents parents.txt --make-bed --out panel_nf > /dev/null 2>&1
check nonfounders panel_nf 0.01
echo "$n comparisons, $fail mismatches"
[ $fail -eq 0 ]
