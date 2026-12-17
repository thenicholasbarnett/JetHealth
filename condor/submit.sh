#!/bin/bash
# condor jobs of runJetHealth, NFILES forests per job, run on lxplus after
# cmsenv + building in build/
#
# usage: bash condor/submit.sh LIST YEAR OUTDIR [NFILES] [-n]
#   LIST    file list (data/lists/make_lists.sh BASE NAME xrootd). /store/...
#           lines are read through the CMS redirector, that needs a grid proxy
#           (voms-proxy-init -voms cms -rfc -valid 192:00)
#   YEAR    2023, 2024 or 2025 (veto map, corrections)
#   OUTDIR  outputs go to OUTDIR/<list name>/<timestamp>/output_N.root
#   NFILES  forests per job, default 2
#   -n      write the submission without submitting
#
# jet tree / filters / flavor: set JETHEALTH_ARGS, e.g.
#   JETHEALTH_ARGS="-jets akCs4FlowPFJetAnalyzer/t" bash condor/submit.sh ...
#   JETHEALTH_ARGS="-system OO -population 1" bash condor/submit.sh ...

set -euo pipefail

if [[ $# -lt 3 ]]; then
    sed -n '2,18p' "$0"
    exit 1
fi

LIST="$(realpath "$1")"
YEAR="$2"
OUTDIR="$3"
NFILES="${4:-2}"
NOSUBMIT=false
if [[ "${!#}" == "-n" ]]; then
    NOSUBMIT=true
    if [[ "${4:-}" == "-n" ]]; then
        NFILES=2
    fi
fi

if [[ -z "${CMSSW_BASE:-}" ]]; then
    echo "ERROR: run cmsenv first" >&2
    exit 1
fi

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="${REPO}/build/bin/runJetHealth"
if [[ ! -x "${BIN}" ]]; then
    echo "ERROR: ${BIN} not built" >&2
    exit 1
fi

# anything not on CERN EOS is read with the submitter's grid proxy
PROXY=""
REMOTE="$(awk '/^(\/store\/|root:\/\/)/ && !/^root:\/\/eoscms.cern.ch\// { n++ } END { print n + 0 }' "${LIST}")"
if [[ "${REMOTE}" -gt 0 ]]; then
    if ! voms-proxy-info -exists -valid 24:00 2>/dev/null; then
        echo "ERROR: ${REMOTE} files in ${LIST} are outside CERN EOS, that needs a grid proxy with > 24 h left:" >&2
        echo "  voms-proxy-init -voms cms -rfc -valid 192:00" >&2
        exit 1
    fi
    PROXY="x509userproxy         = $(voms-proxy-info -path)"
fi

NAME="$(basename "${LIST}" .txt)"
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
WORK="${REPO}/condor/submissions/${NAME}/${STAMP}"
OUT="${OUTDIR}/${NAME}/${STAMP}"
mkdir -p "${WORK}/lists" "${WORK}/logs"
mkdir -p "${OUT}"
cp "${LIST}" "${WORK}/"

# one chunk list per job
grep -v '^\s*$' "${LIST}" | grep -v '^#' |
    sed 's|^/store/|root://cms-xrd-global.cern.ch//store/|' |
    split -l "${NFILES}" -d -a 5 - "${WORK}/lists/chunk_"
: > "${WORK}/jobs.txt"
N=0
for chunk in "${WORK}"/lists/chunk_*; do
    echo "${chunk}, ${OUT}/output_${N}.root" >> "${WORK}/jobs.txt"
    N=$((N + 1))
done

cat > "${WORK}/submit.condor" <<EOF
universe              = vanilla
executable            = ${REPO}/condor/run_job.sh
arguments             = ${CMSSW_BASE} ${BIN} \$(chunk) \$(out) ${YEAR}
environment           = "JETHEALTH_ARGS='${JETHEALTH_ARGS:-}'"
output                = ${WORK}/logs/job_\$(ProcId).out
error                 = ${WORK}/logs/job_\$(ProcId).err
log                   = ${WORK}/logs/jobs.log
+JobFlavour           = "microcentury"
JobBatchName          = "JetHealth_${NAME}"
request_cpus          = 1${PROXY:+
${PROXY}}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT

queue chunk, out from ${WORK}/jobs.txt
EOF

echo "${N} jobs, ${NFILES} files each: ${WORK}"
echo "outputs: ${OUT}"
if [[ "${NOSUBMIT}" == true ]]; then
    echo "-n: not submitted, condor_submit ${WORK}/submit.condor"
else
    condor_submit "${WORK}/submit.condor"
fi
