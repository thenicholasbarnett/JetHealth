#!/bin/bash
# one file list per sample, run on lxplus
# usage: bash data/lists/make_lists.sh [xrootd]
#   xrootd: write root://eoscms.cern.ch/ paths (condor) instead of /eos (lxplus)

base=/eos/cms/store/group/phys_heavyions/nbarnett/HiForest
here=$(dirname "$0")

for sample in MC/prompt MC/rereco DATA/prompt DATA/rereco_promptGT DATA/rereco_offlineGT; do
    kind=${sample%%/*}
    reco=${sample#*/}
    for sys in 2023PbPb 2024PbPb; do
        dir=${base}/${kind}/2026rereco/${reco}/${sys}
        if [ ! -d ${dir} ]; then
            echo "no ${dir}, skipped"
            continue
        fi
        out=${here}/${kind}_${reco}_${sys}.txt
        find ${dir} -name '*.root' -not -path '*/failed/*' | sort > ${out}
        if [ "$1" == "xrootd" ]; then
            sed -i 's|^/eos|root://eoscms.cern.ch//eos|' ${out}
        fi
        echo "${out}: $(wc -l < ${out}) files"
    done
done
