#!/usr/bin/env bash
# download the MTBLS9264 metadata and checksums, and look up the size of every raw file
# no spectra are downloaded here
# usage: bash scripts/02_download_metadata.sh [--force]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"
load_conf
STAGE="02_download_metadata"
FORCE=0
for arg in "$@"; do
    case "$arg" in
        --force) FORCE=1 ;;
        --help|-h) echo "usage: bash scripts/02_download_metadata.sh [--force]"; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 2 ;;
    esac
done
stage_skip_if_done "$STAGE" "$FORCE"
stage_start "$STAGE"
# the metadata is under 1 MB, so this only checks that the drive still has its 2 GB free
require_space $((5 * 1024 * 1024))

run_python_measured "$STAGE" "$(native_path "$ROOT/scripts/lib/fetch_metadata.py")" --root "$(native_path "$ROOT")"

stage_finish "$STAGE" "$MEASURED_RSS" "$(awk -F'\t' 'NR == 2 {printf "%d raw files, %d bytes", $8, $9}' "$ROOT/results/mtbls9264_study.tsv")"
