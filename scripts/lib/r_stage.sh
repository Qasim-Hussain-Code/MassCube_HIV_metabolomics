#!/usr/bin/env bash
# the same as py_stage.sh, for an R script
# usage: r_stage.sh <stage> <script.R> [--force]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
# shellcheck source=common.sh
source "$ROOT/scripts/lib/common.sh"
load_conf
STAGE="$1"
SCRIPT="$2"
FORCE=0
[[ "${3:-}" == "--force" ]] && FORCE=1
stage_skip_if_done "$STAGE" "$FORCE"
stage_start "$STAGE"
run_r_measured "$STAGE" "$(native_path "$ROOT/$SCRIPT")"
stage_finish "$STAGE" "$MEASURED_RSS" "$SCRIPT"
