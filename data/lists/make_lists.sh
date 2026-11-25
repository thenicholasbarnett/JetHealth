#!/bin/bash
# one file list per BASE/<version>/<system> directory, run on lxplus
# usage: bash data/lists/make_lists.sh BASE NAME [xrootd]
#   BASE    forest dir laid out as <version>/<system>/..., e.g.
#           /eos/cms/store/group/phys_heavyions/nbarnett/HiForest/DATA/2026rereco
#   NAME    list prefix, lists are NAME_<version>_<system>.txt (e.g. DATA, MC)
#   xrootd  write root://eoscms.cern.ch/ paths (condor) instead of /eos (lxplus)

if [ $# -lt 2 ]; then
    sed -n '2,7p' "$0"
    exit 1
fi

base=${1%/}
name=$2
here=$(dirname "$0")

if [ ! -d ${base} ]; then
    echo "ERROR: no ${base}" >&2
    exit 1
fi

for dir in $(find ${base} -mindepth 2 -maxdepth 2 -type d | sort); do
    sys=$(basename ${dir})
    reco=$(basename $(dirname ${dir}))
    out=${here}/${name}_${reco}_${sys}.txt
    find ${dir} -name '*.root' -not -path '*/failed/*' | sort > ${out}
    if [ "$3" == "xrootd" ]; then
        sed -i 's|^/eos|root://eoscms.cern.ch//eos|' ${out}
    fi
    echo "${out}: $(wc -l < ${out}) files"
done
