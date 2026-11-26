#!/usr/bin/env bash
# check the injections, filter the features and run the antiretroviral positive control
# then write the tables that 09_statistics.R reads
# usage: bash scripts/08_qc_filters.sh [--force]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"
load_conf
FORCE=0
for arg in "$@"; do
    case "$arg" in
        --force) FORCE=1 ;;
        --help|-h) echo "usage: bash scripts/08_qc_filters.sh [--force]"; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 2 ;;
    esac
done
STAGE="08_qc_filters"
stage_skip_if_done "$STAGE" "$FORCE"
stage_start "$STAGE"

run_python_measured "$STAGE" "$(native_path "$ROOT/scripts/lib/qc_filters.py")" --root "$(native_path "$ROOT")"

stage_finish "$STAGE" "$MEASURED_RSS" "$(awk -F'\t' 'NR == 2 {print "positive control passes: " $1}' "$ROOT/results/antiretroviral_control_verdict.tsv")"
