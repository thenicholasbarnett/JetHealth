#!/bin/bash
# HFtowers centrality table of a GlobalTag, from the conditions DB, as
# data/centrality/<GT>.txt (one bin_edge per line, payload order). On lxplus
# after cmsenv.
#
# usage: bash data/centrality/get_table.sh GLOBALTAG
#   e.g. 132X_mcRun3_2023_realistic_HI_v10 (2023 prompt MC)
#        141X_mcRun3_2024_realistic_HI_v11 (2024 prompt MC)

set -euo pipefail

if [[ $# -ne 1 ]]; then
    sed -n '2,8p' "$0"
    exit 1
fi

GT="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="${HERE}/${GT}.txt"

# HeavyIonRcd, label HFtowers (centralityVariable in CentralityBin_cfi)
TAG=$(conddb list "${GT}" | awk '$1 == "HeavyIonRcd" && $2 == "HFtowers" {print $3}')
if [[ -z "${TAG}" ]]; then
    echo "ERROR: no HeavyIonRcd/HFtowers in ${GT}, conddb list ${GT} | grep HeavyIon:" >&2
    conddb list "${GT}" | grep -i heavyion >&2 || true
    exit 1
fi

# last IOV's payload (MC tags have one)
HASH=$(conddb list "${TAG}" | grep -oE '\b[0-9a-f]{40}\b' | tail -1)
if [[ -z "${HASH}" ]]; then
    echo "ERROR: no payload hash in conddb list ${TAG}" >&2
    exit 1
fi

XML="$(mktemp)"
conddb dump "${HASH}" > "${XML}"

{
    echo "# ${GT}"
    echo "# HeavyIonRcd HFtowers ${TAG}"
    echo "# payload ${HASH}"
    grep -oE '<bin[-_]edge>[^<]+</bin[-_]edge>' "${XML}" | sed -E 's|</?bin[-_]edge>||g'
} > "${OUT}"

N=$(grep -vc '^#' "${OUT}")
if [[ "${N}" -ne 200 ]]; then
    echo "ERROR: ${N} bin edges in ${OUT}, expected 200; raw dump kept in ${XML}" >&2
    exit 1
fi
rm -f "${XML}"
echo "${OUT}: ${TAG}, 200 edges, $(sed -n 4p "${OUT}") ... $(tail -1 "${OUT}")"
