#!/usr/bin/env bash
# checks the m/z tolerance on the six pilot files and estimates the time and disk the whole ion mode will need
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"
load_conf
MODE=""
FORCE=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode) MODE="$2"; shift 2 ;;
        --force) FORCE=1; shift ;;
        --help|-h) echo "usage: scripts/05_pilot_rules.sh --mode pos|neg [--force]"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
case "$MODE" in pos|neg) ;; *) echo "05_pilot_rules: --mode pos or --mode neg is required" >&2; exit 2 ;; esac
STAGE="05_rules_$MODE"
stage_skip_if_done "$STAGE" "$FORCE"
stage_start "$STAGE"

RULES="$(native_path "$ROOT/scripts/lib/pilot_rules.py")"
set +e
run_python_measured "$STAGE" "$RULES" --root "$(native_path "$ROOT")" --mode "$MODE"
rc=$?
set -e
if [[ $rc -eq 10 ]]; then
    # exit code 10 means the tolerance was widened, so we process the pilot again
    # from the raw files we kept (no new download)
    echo "$STAGE: tolerance widened; processing the pilot again from its kept raw files"
    any_python "$RULES" --root "$(native_path "$ROOT")" --mode "$MODE" --reset-pilot
    bash "$ROOT/scripts/04_process_mode.sh" --mode "$MODE" --pilot --force
    run_python_measured "$STAGE" "$RULES" --root "$(native_path "$ROOT")" --mode "$MODE"
elif [[ $rc -ne 0 ]]; then
    exit "$rc"
fi

# a widened mode has two decision rows, so we print them all
# (the column is found by name, since the last column is now the time)
stage_finish "$STAGE" "$MEASURED_RSS" "$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "decision") c = i; next} {d = d (d == "" ? "" : "; ") $c} END {print d}' "$ROOT/results/${MODE}_mz_rule.tsv")"
