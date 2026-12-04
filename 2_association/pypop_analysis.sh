#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    printf 'Usage: bash %s INPUT_POP OUTPUT_DIR CONFIG_INI\n' "${0##*/}" >&2
    exit 2
fi

input_pop="$1"
output_dir="$2"
config_ini="$3"

command -v pypop >/dev/null || { printf 'Error: pypop not found in PATH.\n' >&2; exit 1; }

mkdir -p -- "$output_dir"
pypop -c "$config_ini" -o "$output_dir" "$input_pop"
