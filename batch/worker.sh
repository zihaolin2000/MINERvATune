#!/usr/bin/env bash
set -eo pipefail
[[ $# == 1 ]] || { echo 'worker.sh REMOTE_OUTPUT' >&2; exit 2; }
remote_output=$1
source /cvmfs/fermilab.opensciencegrid.org/products/common/etc/setup
setup ifdhc
command -v ifdh >/dev/null
set -u
: "${INPUT_TAR_DIR_LOCAL:?Missing code payload}"
shard=${PROCESS:-${CONDOR_PROCESS:-}}
[[ $shard =~ ^[0-9]+$ ]] || { echo 'Missing numeric jobsub PROCESS index' >&2; exit 2; }
work=$(mktemp -d "${_CONDOR_SCRATCH_DIR:-$PWD}/minerva-tune.XXXXXX")
project="$work/project"
mkdir -p "$project" "$work/env"
cp -a "$INPUT_TAR_DIR_LOCAL/". "$project/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
# Read the manifest before the packed Python environment is available.
readarray -t env_fields < <(python3 - "$project/manifest.json" "$shard" <<'PY'
import json,sys
with open(sys.argv[1]) as f: m=json.load(f)
assert 0 <= int(sys.argv[2]) < len(m['jobs'])
print(m['environment']['path'])
print(m['environment']['size_bytes'])
PY
)
[[ ${#env_fields[@]} == 2 ]]
ifdh cp "${env_fields[0]}" "$work/env.tar.gz"
[[ $(stat -c %s "$work/env.tar.gz") == "${env_fields[1]}" ]]
tar -xzf "$work/env.tar.gz" -C "$work/env"
rm "$work/env.tar.gz"
set +u
source "$work/env/bin/activate"
conda-unpack
set -u
export CODE="$project/mat"
export MPARAMFILESROOT=/cvmfs/minerva.opensciencegrid.org/minerva/CentralizedFluxAndReweightFiles/MParamFiles
export MPARAMFILES="$MPARAMFILESROOT/data"
export MATFLUXANDWEIGHTFILES=/cvmfs/minerva.opensciencegrid.org/minerva/CentralizedFluxAndReweightFiles/MATFluxAndReweightFiles
export PLOTUTILSROOT="$CODE/opt/lib" PLOTUTILSTYPE=STANDALONE PLOTUTILSVERSION=ROOT6
ln -s "$MATFLUXANDWEIGHTFILES" "$PLOTUTILSROOT/data"
export LD_LIBRARY_PATH="$PLOTUTILSROOT:$work/env/lib:${LD_LIBRARY_PATH:-}"
export ROOT_INCLUDE_PATH="$CODE/opt/include/PlotUtils:$CODE/opt/include:${ROOT_INCLUDE_PATH:-}"
# MAT was built against ROOT 6.28. Fail before transferring a MAD file if
# the packed environment is incompatible.
python -B - <<'PY'
import ROOT,os
from pathlib import Path
assert ROOT.gROOT.GetVersion().startswith('6.28'), ROOT.gROOT.GetVersion()
for name in ('libMAT', 'libMAT-MINERvA'):
    if ROOT.gSystem.Load(str(Path(os.environ['CODE'])/'opt/lib'/name)) < 0:
        raise RuntimeError(f'Cannot load {name}')
print('Worker ROOT and MAT loaded successfully', flush=True)
PY
python -B -u "$project/batch/worker.py" "$project" "$shard" "$work" "$remote_output"
