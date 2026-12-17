#!/bin/bash
# every corrected pT plot of one dataset, from merged runJetHealth outputs
#
# usage: bash macros/populationPlots.sh LABEL OUTDIR NAME=file.root [NAME=...]
#   LABEL   e.g. 2024ppRef, plots go to OUTDIR/LABEL_NAME/
#   NAME    MC, or a data name (HP, ZB, RP0, ...); data get data / MC plots
#           when an MC file is given
# jet ID / veto map plots need -population 1 outputs, skipped otherwise
#
# environment: BIN (default build/bin), COLLECTION (default the first in each
#   file), JSON (veto map JSON, adds the eta-phi plots), PTNORM (data / MC
#   normalization, default 20)

set -euo pipefail

if [[ $# -lt 3 ]]; then
    sed -n '2,14p' "$0"
    exit 1
fi

LABEL="$1"
OUT="$2"
shift 2
BIN="${BIN:-build/bin}"
OPTS=()
if [[ -n "${COLLECTION:-}" ]]; then
    OPTS+=(-collection "${COLLECTION}")
fi

MC=""
for a in "$@"; do
    if [[ "${a%%=*}" == MC ]]; then
        MC="${a#*=}"
    fi
done

INS=""
LABS=""
for a in "$@"; do
    name="${a%%=*}"
    file="${a#*=}"
    c=(-input "${file}" -label "${LABEL}_${name}" -output "${OUT}" "${OPTS[@]}")
    if [[ "${name}" == MC ]]; then
        "${BIN}/plotResponseStages" "${c[@]}"
        "${BIN}/plotStages" "${c[@]}"
    elif [[ -n "${MC}" ]]; then
        "${BIN}/plotStages" "${c[@]}" -inputMC "${MC}" -ptnorm "${PTNORM:-20}"
    else
        "${BIN}/plotStages" "${c[@]}"
    fi

    if ! "${BIN}/plotVetoMapCompare" "${c[@]}" 2>/dev/null; then
        echo "${name}: no population sparses, skipping the selection plots"
        continue
    fi
    INS+="${INS:+,}${file}"
    LABS+="${LABS:+,}${name}"
    jets=(PF Calo)
    if [[ "${name}" == MC ]]; then
        jets+=(Gen)
    fi
    for j in "${jets[@]}"; do
        "${BIN}/plotVetoMapCompare" "${c[@]}" -jets "${j}"
        for m in jetvetomap jetvetomap_all; do
            "${BIN}/plotPopulation" "${c[@]}" -jets "${j}" -map "${m}"
        done
    done
    for m in jetvetomap jetvetomap_all; do
        if [[ -n "${JSON:-}" ]]; then
            "${BIN}/plotPopulationEtaPhi" "${c[@]}" -json "${JSON}" -map "${m}"
        fi
        if [[ "${name}" == MC ]]; then
            "${BIN}/plotResponseSelection" "${c[@]}" -map "${m}"
        fi
    done
    if [[ "${name}" == MC ]]; then
        "${BIN}/plotResponseSelection" "${c[@]}" -map both
    fi
done

if [[ -n "${INS}" ]]; then
    "${BIN}/plotVetoPt" -input "${INS}" -label "${LABS}" -output "${OUT}/${LABEL}_vetopt" "${OPTS[@]}"
fi
