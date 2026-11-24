#!/bin/bash
# The built-in window reader against the tabix program: random windows (and windows at the very
# start, past the end, and on a chromosome that is absent) on each given table; the lines
# returned must be identical.
# Usage: 06_tabix_reader.sh <windows per table> <table.gz> [<table.gz> ...]   (TABIX, SUSIE_FAST_BIN)
set -uo pipefail
N=$1; shift
T=${TABIX:-tabix}; S=${SUSIE_FAST_BIN:-susie_fast}
n=0; bad=0
for f in "$@"; do
  chrs=($($T -l "$f"))
  for i in $(seq 1 $N); do
    c=${chrs[$((RANDOM % ${#chrs[@]}))]}
    case $((i % 10)) in
      0) s=1; e=$((RANDOM * 30 + 1)) ;;                                  # from the very start
      1) s=$((240000000 + RANDOM * 3000)); e=$((s + 5000000)) ;;         # around or past the end
      2) c=chrNOPE; s=1; e=1000000 ;;                                    # absent chromosome
      3) s=$((RANDOM * 7000 + RANDOM)); e=$s ;;                          # a single position
      *) s=$((RANDOM * 7000 + RANDOM)); e=$((s + RANDOM * (i % 7 + 1) * 20)) ;;
    esac
    a=$($T "$f" "$c:$s-$e" 2>/dev/null | md5sum); b=$($S window "$f" "$c:$s-$e" 2>/dev/null | md5sum)
    n=$((n + 1))
    if [ "$a" != "$b" ]; then bad=$((bad + 1)); echo "MISMATCH $f $c:$s-$e"; fi
  done
done
echo "$n windows, $bad mismatches"
[ $bad -eq 0 ]
