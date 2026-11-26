#!/usr/bin/env bash
# annotate both ion modes against the MS/MS libraries and write the normalised tables
# the 3.3 GB database is only downloaded once both modes' scan caches are gone, to save disk space
# usage: bash scripts/07_annotate.sh [--force]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"
load_conf
FORCE=0
for arg in "$@"; do
    case "$arg" in
        --force) FORCE=1 ;;
        --help|-h) echo "usage: bash scripts/07_annotate.sh [--force]"; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 2 ;;
    esac
done
STAGE="07_annotate"
stage_skip_if_done "$STAGE" "$FORCE"
stage_start "$STAGE"

# this took 7.3 h on our laptop and about 6 GB of memory at its peak
run_python_measured "$STAGE" "$(native_path "$ROOT/scripts/lib/annotate.py")" --root "$(native_path "$ROOT")"

stage_finish "$STAGE" "$MEASURED_RSS" "$(awk -F'\t' 'NR == 2 {printf "%s spectra, loaded in %s s, +%s MB", $2, $3, $6}' "$ROOT/results/database_load.tsv")"
