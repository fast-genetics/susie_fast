# Spent set for susie_fast 2.2.3

[Protocol and original verdict](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812603871) · [Review report](../../../docs/VALIDATION.md#held-out-review)

The manifest records all 600 calls and SHA-256 values for their inputs, generation
scripts and answers. The answers are reproducible from public and simulated data.
Keep this set for regression checks. A new independent review needs different inputs.

| SHA-256 of | Digest |
|---|---|
| Frozen manifest | `3716124d6a3a92f03775b79136d8829ca4a0932e32a07770495fe4c1b0d81fc8` |
| Comparison file list before replay | `9a45d9cbd6d30eb02d3b4a45c0149da3b584d2ea2cffc504d4a7969b00345471` |
| Published v2.2.3 Linux executable | `af3b2cc61994662163db8e1d277622a5da4685bccad908b9c60dfd45a792dc17` |
| Local 2.2.4 candidate Linux executable | `e943ace95b01768241d6a05b801732bc70728c5654e7904685d7aab5bf8fad2c` |
| Candidate R wrapper | `476acc4d390f6b8a6f7d5c5512ff6c5cdd3b3d999103e2a18e2f971f81718d27` |
| R executable | `b62c8373fa0be1afa6ec9ada300026dfae57af276b8c497e4bf837b14ed6acb4` |
| Rscript | `4993d943972fc75364b7d91685f36f6b179c4cd9ef69cdd2c56c13c9e3ee93d5` |
| PLINK 2 | `7876f881acd48de7fd08e5255294e892b64d2e26256c7c469396330a893eb2e5` |
| tabix | `89dd90cc677bdce206d954f5c4c18ce370831505b844d8ef17231fb60bdf2098` |
| bgzip | `4b3dc9516d9209c17a0d73af0af4471208f3328e7bb520d894ae1bf44b0b8808` |
| CRAN susieR 0.12.35 source archive | `ede62644fbbeb5e534e4d049638a990f8e2ffcf54f9c67054c9a5038e9600d3a` |

## Reproduce

Use a fresh working copy of this directory outside the source tree. The commands
below assume the repository root is in `repo`, the original image in `image` and
the published v2.2.3 binary in `old`, all absolute paths visible to the container.
Build the candidate with `./build.sh` from the repository root. Use Python 3,
NumPy 2.3.5, Bash, GNU coreutils and the [pinned recipe](../../../container/original/).
The review used Docker with that recipe's micromamba 2.0.5 base, the exact conda
builds in environment.yml installed from an explicit local package list and the
archived CRAN source. The commands here use the equivalent Apptainer recipe.

The public data come from susieR 0.14.2's N3finemapping, chromosome 19, second
trait. The panel comes from the included fast-genetics simulate.py. The seed is
741826. Three standalone public fits including R startup took 5.5–6.7 seconds
each under load. The set was sized at roughly one hour of standalone calls.
Batching the original calls in one R process per version reduced the total time
inside the 562 model calls to about five minutes.

```bash
set -euo pipefail
export LC_ALL=C.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
original() { apptainer exec "$image" "$@"; }
python3 simulate.py --n 533 --m 197 --k 4 --ld .91 --founders 83 --missing .032 \
  --seed 741826 --traits 2 --causal 4 --h2 .23 --spacing 47 --out panel
original bash prepare.sh
python3 freeze.py > regenerated.sha256
cmp manifest.sha256 regenerated.sha256
sha256sum --quiet -c manifest.sha256
sha256sum --quiet -c comparison.sha256
original Rscript export.R > decoded.tsv
git -C "$repo" show v2.2.3:r/susie_fast.R > old.R

review_run() {
  local label=$1 wrapper=$2 binary=$3
  shift 3
  original Rscript replay.R "$wrapper" "$binary" "$label"
  python3 cli.py "$binary" "$label"
  original Rscript compare.R "$label" "$@" > "$label-r.tsv"
  python3 compare_cli.py "$label" > "$label-cli.tsv"
  python3 summary.py "$label"
  original Rscript check.R "$wrapper" "$binary" "$label" "$repo/tests/golden"
  python3 control.py "$binary" "$label-control"
  python3 compare_cli.py "$label-control" control
}
review_run first old.R "$old"
review_run candidate "$repo/r/susie_fast.R" "$repo/bin/susie_fast" first
python3 cli_delta.py first candidate
cmp first.tsv "$repo/validation/heldout/2026-12-17/first.tsv"
cmp candidate.tsv "$repo/validation/heldout/2026-12-17/candidate.tsv"
```

## Reading the results

[First](first.tsv) and [candidate](candidate.tsv) list the first differing
position per field, in manifest order. Byte offsets start at one. An error where
a fit was expected leaves fit fields missing. See [conditions](conditions.md).
The R comparison also tests a byte mutation in a copy of the expected alpha
matrix and compares against the first run. The only path normalization is a
random temporary filename when comparing errors across runs. CLI comparisons
decode floating-point results with round-trip precision. Timing and progress
lines are discarded. The bare LD command and the exact-mode fit using its first
matrix are separate controls. Both times all 13 matched.

For OMP, PLINK and the R wrapper the thread count was one. CLI fit and LD used
the executable's default worker count (two here). The two damaged-file cases
check CLI rejection and diagnostics against the interface. Tabix confirmed the
truncated BGZF stream was unreadable. A short raw matrix is a file-format check,
since susieR accepts an in-memory matrix. No prior review inputs were used.
