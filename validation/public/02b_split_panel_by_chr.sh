#!/bin/bash
# Per-chromosome copies of a panel fileset: <prefix>_chr1 ... <prefix>_chr22.
# plink2 parses the variant table of the whole fileset in every call. With a whole-genome panel
# that is hundreds of megabytes per region, and a few hundred stage-1 jobs doing it at once
# congest a shared filesystem. The per-chromosome files hold the same genotypes in the same
# order, so the LD matrices are the same bytes.
#
# Usage: 02b_split_panel_by_chr.sh <panel prefix> [threads] [output prefix, default the panel prefix]
# Needs plink2 (or PLINK2=/path/to/plink2). Then set PANEL='<output prefix>_chr{chr}' for stages 1 and 2.
set -euo pipefail
B=$1; TH=${2:-4}; O=${3:-$B}
P=${PLINK2:-plink2}
for c in $(seq 1 22); do
  [ -f ${O}_chr$c.done ] && continue
  $P --bfile $B --chr $c --memory 2500 --make-bed --out ${O}_chr$c --threads $TH > /dev/null
  touch ${O}_chr$c.done
done
echo "SPLIT_DONE $O"
