#!/bin/bash
# Track B metastasis run, step 1a: download the Yale images (43 GB) straight to the cluster.
# Needs no admin rights: Ruby comes from conda-forge into the data folder. Safe to rerun.
set -euo pipefail
: "${METS_DATA:?Set METS_DATA first}"
T=$METS_DATA/tools; mkdir -p "$T" "$METS_DATA/yale"
export MAMBA_ROOT_PREFIX=$T/mamba GEM_HOME=$T/gems
if [ ! -x "$T/bin/micromamba" ]; then
  curl -fsSL --retry 5 -o "$T/mm.tar.bz2" https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.3.2-0.tar.bz2
  tar xjf "$T/mm.tar.bz2" -C "$T" bin/micromamba
fi
[ -x "$T/ruby/bin/ruby" ] || "$T/bin/micromamba" create -y -q -p "$T/ruby" -c conda-forge "ruby>=3.4,<3.5" c-compiler cxx-compiler make
export PATH=$T/bin:$T/ruby/bin:$PATH
[ -x "$T/bin/ascli" ] || gem install --no-document --bindir "$T/bin" aspera-cli -v 4.30.0
ascli config ascp install
[ "${1:-}" = "--tools-only" ] && { ascli --version; exit 0; }
# The public link behind "Download (43gb)" on
# https://www.cancerimagingarchive.net/collection/yale-brain-mets-longitudinal/
C='eyJyZXNvdXJjZSI6InBhY2thZ2VzIiwidHlwZSI6ImV4dGVybmFsX2Rvd25sb2FkX3BhY2thZ2UiLCJpZCI6IjEwNTIiLCJwYXNzY29kZSI6IjRhZDhmNzZjNzYwNTBiZmNiNWUwOWIxODIzYjVhMWUwYjA5YTZmN2IiLCJwYWNrYWdlX2lkIjoiMTA1MiIsImVtYWlsIjoiaGVscEBjYW5jZXJpbWFnaW5nYXJjaGl2ZS5uZXQifQ=='
ascli faspex5 packages receive --url="https://faspex.cancerimagingarchive.net/aspera/faspex/public/package?context=$C" --to-folder="$METS_DATA/yale"
find "$METS_DATA/yale" -name '*.zip' -print -execdir unzip -qn {} \;
echo "YALE DONE: $(find "$METS_DATA/yale" -name '*.nii*' | wc -l) image files, $(du -sh "$METS_DATA/yale" | cut -f1)"
