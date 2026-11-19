#!/bin/bash -l
# one condor job: runJetHealth on a chunk list, output copied to OUTPUT
# usage: run_job.sh CMSSW_BASE BIN CHUNK OUTPUT YEAR
# extra runJetHealth flags from $JETHEALTH_ARGS

set -euo pipefail

CMSSW_DIR="$1"
BIN="$2"
CHUNK="$3"
OUTPUT="$4"
YEAR="$5"

START="$(pwd)"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "${CMSSW_DIR}/src"
eval "$(scramv1 runtime -sh)"
cd "${START}"

echo "$(hostname): $(wc -l < "${CHUNK}") files from ${CHUNK}"
# shellcheck disable=SC2086
"${BIN}" -input "${CHUNK}" -output out.root -year "${YEAR}" ${JETHEALTH_ARGS:-}

# EOS through xrootd, anything else plain cp
if [[ "${OUTPUT}" == /eos/* ]]; then
    xrdcp -f out.root "root://eoscms.cern.ch/${OUTPUT}"
else
    cp out.root "${OUTPUT}"
fi
rm -f out.root
