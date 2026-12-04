#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    printf 'Usage: bash %s INPUT_FILE OUTPUT_DIR [PYHLA_DIR]\n' "${0##*/}" >&2
    exit 2
fi

input_file=$(realpath "$1")
output_dir=$(realpath -m "$2")
pyhla_dir="${3:-${PYHLA_DIR:-./PyHLA}}"


if [[ ! -f "$pyhla_dir/PyHLA.py" ]]; then
    printf 'Error: PyHLA.py not found in %s\n' "$pyhla_dir" >&2
    exit 1
fi

mkdir -p -- "$output_dir"
cd -- "$pyhla_dir"


# Zygosity analysis (allele level)
python PyHLA.py \
    --input "$input_file" \
    --zygosity \
    --level allele \
    --out "$output_dir/zygosity.txt" \
    --print

