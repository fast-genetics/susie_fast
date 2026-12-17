#!/bin/bash
set -euo pipefail
# Run in a clean copy inside the pinned environment, after generating panel.*
plink2 --bfile panel --threads 1 --maf .01 --r-unphased square bin4 ref-based --out base
Rscript cases.R
for v in 0.14.2 0.12.35; do Rscript original.R "$v"; done
Rscript pipeline.R
