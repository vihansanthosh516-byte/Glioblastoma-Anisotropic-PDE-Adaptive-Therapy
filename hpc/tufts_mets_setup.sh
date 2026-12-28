#!/bin/bash
# Track B metastasis run, step 1. Login node (needs internet), from the repo folder. Safe to rerun.
# See paper/trackB_mets_hpc_runbook_2026-12-28.md.
set -euo pipefail
DATA=${METS_DATA:-$PWD/data/external/mets}
mkdir -p "$DATA/spain" "$DATA/yale" logs
get() { curl -fL --retry 5 -C - -o "$1" "$2" || [ $? -eq 33 ]; }
md5() { echo "$2  $1" | md5sum -c -; }

[ -x venv-mets/bin/python ] || uv venv --python 3.13 venv-mets
# aurora pins an old "path"; the tested set needs --no-deps for it
grep -v '^brainles_aurora' requirements-track-b-mets.txt > /tmp/mets_req_$$.txt
uv pip install --no-cache --python venv-mets/bin/python -r /tmp/mets_req_$$.txt
uv pip install --no-cache --python venv-mets/bin/python --no-deps brainles_aurora==0.2.7
SITE=$(venv-mets/bin/python -c "import sysconfig;print(sysconfig.get_paths()['purelib'])")

W=$SITE/brainles_aurora/weights_v1.0.0; mkdir -p "$W"
curl -fL --retry 5 -o "$W/t1c-o_best.tar" https://zenodo.org/api/records/10557069/files/t1c-o_best.tar/content
md5 "$W/t1c-o_best.tar" 5cbb214b74196c985bde38401e0474df
B=$HOME/hd-bet_params/release_2.0.0; mkdir -p "$B"
curl -fL --retry 5 -o "$DATA/hdbet.zip" "https://zenodo.org/records/14445620/files/release_v1.5.0.zip?download=1"
echo "125c40e2a19acd8827a42a0e922c6140ed5518e20ff7ccfadc0ebdf32e17dfc8  $DATA/hdbet.zip" | sha256sum -c -
unzip -qo "$DATA/hdbet.zip" -d "$B"
venv-mets/bin/python -c "from brainles_preprocessing.utils.zenodo import fetch_atlases; print(fetch_atlases())"

if [ ! -f "$DATA/spain/.done" ]; then
  get "$DATA/NIFTIs_Images.zip" https://ndownloader.figshare.com/files/39604831
  md5 "$DATA/NIFTIs_Images.zip" 4e28d17562c90c600817e87e796b3130
  get "$DATA/NIFTIs_Masks.zip" https://ndownloader.figshare.com/files/39603652
  md5 "$DATA/NIFTIs_Masks.zip" d37de50be4a2b7ce270ce1102ddceddd
  unzip -qo "$DATA/NIFTIs_Images.zip" -d "$DATA/spain"
  unzip -qo "$DATA/NIFTIs_Masks.zip" -d "$DATA/spain"
  touch "$DATA/spain/.done"
  rm "$DATA/NIFTIs_Images.zip" "$DATA/NIFTIs_Masks.zip"   # saves space; scratch is 100 GB
fi

venv-mets/bin/python src/track_b_mets_outline.py index --spain "$DATA/spain" --yale "$DATA/yale"
echo "SETUP DONE"
