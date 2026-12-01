#!/bin/bash
# Builds the Apptainer image of a release locally and attaches it to that release.
# Usage: container/build_sif.sh <version, e.g. 2.1.0> [--no-upload]      (from the repository root)
# Needs apptainer (no root) and gh. The image holds the binary of the release, not a new build:
# the binary is downloaded, its checksum is verified, and `selftest` runs inside the image.
set -euo pipefail
V=${1:?version}; REPO=fast-genetics/susie_fast
mkdir -p dist
gh release download "v$V" -R $REPO -p susie_fast-x86_64-linux -p susie_fast-x86_64-linux.sha256 -D dist --clobber
(cd dist && sha256sum -c susie_fast-x86_64-linux.sha256)
apptainer build --force dist/susie_fast.sif container/susie_fast.def
apptainer test dist/susie_fast.sif
[ "$(apptainer run dist/susie_fast.sif --version)" = "susie_fast $V" ]
(cd dist && sha256sum susie_fast.sif > susie_fast.sif.sha256)
[ "${2:-}" = "--no-upload" ] || gh release upload "v$V" dist/susie_fast.sif dist/susie_fast.sif.sha256 -R $REPO --clobber
echo "built dist/susie_fast.sif for $V"
