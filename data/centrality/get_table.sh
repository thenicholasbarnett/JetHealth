#!/bin/bash
# HFtowers centrality table of a GlobalTag, from the conditions DB, as
# data/centrality/<GT>.txt (one bin_edge per line, payload order). On lxplus
# after cmsenv.
#
# usage: bash data/centrality/get_table.sh GLOBALTAG [RUN]
#   e.g. 132X_mcRun3_2023_realistic_HI_v10 (2023 prompt MC)
#        141X_mcRun3_2024_realistic_HI_v11 (2024 prompt MC)
#        132X_dataRun3_Prompt_v7 375300 (2023 data)
#        141X_dataRun3_Prompt_v3 388784 (2024 data)
#   RUN: the IOV covering that run, default the last IOV

set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    sed -n '2,11p' "$0"
    exit 1
fi

GT="$1"
RUN="${2:-}"
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="${HERE}/${GT}.txt"

# HeavyIonRcd, label HFtowers (centralityVariable in CentralityBin_cfi)
TAG=$(conddb list "${GT}" | awk '$1 == "HeavyIonRcd" && $2 == "HFtowers" {print $3}')
if [[ -z "${TAG}" ]]; then
    echo "ERROR: no HeavyIonRcd/HFtowers in ${GT}, conddb list ${GT} | grep HeavyIon:" >&2
    conddb list "${GT}" | grep -i heavyion >&2 || true
    exit 1
fi

# IOVs: since + payload hash
IOVS=$(conddb list "${TAG}" | awk '{for (i = 2; i <= NF; i++) if ($i ~ /^[0-9a-f]{40}$/) print $1, $i}')
if [[ -z "${IOVS}" ]]; then
    echo "ERROR: no payload hash in conddb list ${TAG}" >&2
    exit 1
fi
if [[ $(wc -l <<< "${IOVS}") -gt 1 ]]; then
    echo "${TAG} IOVs (since, payload):" >&2
    echo "${IOVS}" >&2
fi
if [[ -n "${RUN}" ]]; then
    IOV=$(awk -v r="${RUN}" '$1 + 0 <= r + 0' <<< "${IOVS}" | tail -1)
else
    IOV=$(tail -1 <<< "${IOVS}")
fi
if [[ -z "${IOV}" ]]; then
    echo "ERROR: no IOV of ${TAG} covers run ${RUN}" >&2
    exit 1
fi
SINCE=${IOV%% *}
HASH=${IOV##* }

XML="$(mktemp)"
conddb dump "${HASH}" > "${XML}"

{
    echo "# ${GT}"
    echo "# HeavyIonRcd HFtowers ${TAG}"
    echo "# payload ${HASH}, IOV since ${SINCE}"
    grep -oE '<bin[-_]edge>[^<]+</bin[-_]edge>' "${XML}" | sed -E 's|</?bin[-_]edge>||g'
} > "${OUT}"

N=$(grep -vc '^#' "${OUT}")
if [[ "${N}" -ne 200 ]]; then
    echo "ERROR: ${N} bin edges in ${OUT}, expected 200; raw dump kept in ${XML}" >&2
    exit 1
fi
rm -f "${XML}"
echo "${OUT}: ${TAG}, 200 edges, $(sed -n 4p "${OUT}") ... $(tail -1 "${OUT}")"
