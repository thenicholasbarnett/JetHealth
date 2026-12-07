#!/bin/bash
# one file list from one or more forest directories (e.g. a CRAB output
# <timestamp> dir), run on lxplus
# usage: bash data/lists/make_list.sh NAME DIR [DIR ...] [xrootd]
#   NAME    list name, written to data/lists/NAME.txt
#   DIR     searched recursively for .root files (failed/ and log/ skipped)
#   xrootd  last argument: write root://eoscms.cern.ch/ paths (condor)

set -euo pipefail

if [[ $# -lt 2 ]]; then
    sed -n '2,7p' "$0"
    exit 1
fi

name=$1
shift
xrootd=false
if [[ "${!#}" == "xrootd" ]]; then
    xrootd=true
    set -- "${@:1:$#-1}"
fi
here=$(dirname "$0")
out=${here}/${name}.txt

for dir in "$@"; do
    if [[ ! -d ${dir} ]]; then
        echo "ERROR: no ${dir}" >&2
        exit 1
    fi
done

find "$@" -name '*.root' -not -path '*/failed/*' -not -path '*/log/*' |
    sort -V > "${out}"
if ${xrootd}; then
    sed -i 's|^/eos|root://eoscms.cern.ch//eos|' "${out}"
fi
if [[ ! -s ${out} ]]; then
    echo "ERROR: no .root files, ${out} is empty" >&2
    exit 1
fi
echo "${out}: $(wc -l < "${out}") files"
