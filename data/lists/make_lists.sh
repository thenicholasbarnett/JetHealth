#!/bin/bash
# one file list per sample, run on lxplus
# usage: bash lists/make_lists.sh [xrootd]
#   xrootd: write root://eoscms.cern.ch/ paths (condor) instead of /eos (lxplus)

base=/eos/cms/store/group/phys_heavyions/nbarnett/HiForest/MC/2026rereco
here=$(dirname "$0")

for reco in prompt rereco; do
    for sys in 2023PbPb 2024PbPb; do
        out=${here}/MC_${reco}_${sys}.txt
        find ${base}/${reco}/${sys} -name '*.root' -not -path '*/failed/*' | sort > ${out}
        if [ "$1" == "xrootd" ]; then
            sed -i 's|^/eos|root://eoscms.cern.ch//eos|' ${out}
        fi
        echo "${out}: $(wc -l < ${out}) files"
    done
done
