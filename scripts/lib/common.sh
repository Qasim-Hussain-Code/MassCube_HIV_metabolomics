#!/usr/bin/env bash
# shared functions that every stage sources: settings, stamps, the disk check and the time and memory log
# these two warnings only show up when this file is checked on its own
# shellcheck disable=SC2218,SC2034

ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
CONF="$ROOT/project.conf"

################## settings and stamps ##################
load_conf() {
    if [[ ! -f "$CONF" ]]; then
        echo "project.conf not found; run scripts/00_configure.sh first" >&2
        exit 1
    fi
    # shellcheck source=/dev/null
    source "$CONF"
}

set_conf() {
    local key="$1" val="$2"
    if grep -q "^$key=" "$CONF"; then
        sed -i.bak "s|^$key=.*|$key=\"$val\"|" "$CONF" && rm -f "$CONF.bak"
    else
        echo "$key=\"$val\"" >> "$CONF"
    fi
}

stamp_file() { echo "$ROOT/logs/$1.done"; }

stage_skip_if_done() {   # <stage> <force 0|1>
    local stage="$1" force="${2:-0}" f
    f="$(stamp_file "$stage")"
    if [[ -f "$f" && "$force" -eq 0 ]]; then
        echo "$stage: already completed on $(head -1 "$f"); skipping (use --force to redo)."
        exit 0
    fi
}

stage_mark_done() {
    mkdir -p "$ROOT/logs"
    date -u +%Y-%m-%dT%H:%M:%SZ > "$(stamp_file "$1")"
}

################## disk check ##################
any_python() {
    # use the python in env/ once it exists, and before that the first python that really runs
    # on Windows, python3 can be the Microsoft Store shortcut, which is on the PATH but does nothing
    if [[ -x "$ROOT/env/python.exe" || -x "$ROOT/env/bin/python" ]]; then
        "$ROOT/scripts/lib/in_env.sh" python "$@"
        return
    fi
    local p
    for p in python python3; do
        if "$p" -c "import sys" >/dev/null 2>&1; then "$p" "$@"; return; fi
    done
    echo "no working Python found" >&2
    return 1
}

native_path() {
    case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) cygpath -w "$1" ;; *) echo "$1" ;; esac
}

project_bytes() {
    # not du, which took more than half an hour over env/ on Windows with the virus scanner running
    any_python -I "$ROOT/scripts/lib/disk_usage.py" "$(native_path "$ROOT")"
}

project_bytes_du() {
    # plain du -sb, only for final_checks.sh
    # du exits with 1 on locked files, but the total it prints is still right
    { du -sb "$ROOT" 2>/dev/null || true; } | awk '{print $1 + 0}'
}

free_bytes() {
    df -Pk "$ROOT" | awk 'NR==2 {printf "%.0f", $4 * 1024}'
}

gb() { awk -v b="$1" 'BEGIN {printf "%.2f", b / 1024^3}'; }

require_space() {   # <incoming_bytes> [current_project_bytes]
    # stop before the project gets too close to the --disk size, or the drive drops below 2 GB free
    # (Windows grows its pagefile on C: whenever it wants, so we keep some space spare)
    local incoming="$1" current="${2:-}" free ceiling floor
    [[ -n "$current" ]] || current="$(project_bytes)"
    free="$(free_bytes)"
    ceiling="$(awk -v g="$DISK_CEILING_GB" 'BEGIN {printf "%.0f", g * 1024^3}')"
    floor="$(awk -v g="$FREE_FLOOR_GB" 'BEGIN {printf "%.0f", g * 1024^3}')"
    if (( current + incoming > ceiling )); then
        echo "disk budget: project is $(gb "$current") GB and the next item adds $(gb "$incoming") GB, above the ${DISK_CEILING_GB} GB ceiling; stopping" >&2
        return 1
    fi
    if (( free - incoming < floor )); then
        echo "disk budget: $(gb "$free") GB free on the drive and the next item needs $(gb "$incoming") GB, which would leave less than ${FREE_FLOOR_GB} GB; stopping" >&2
        return 1
    fi
}

################## time, memory and disk of each stage ##################
STAGE_T0=""
STAGE_DISK0=""

stage_start() {
    STAGE_T0="$(date +%s)"
    STAGE_DISK0="$(project_bytes)"
    echo "$1: project at $(gb "$STAGE_DISK0") GB, $(gb "$(free_bytes)") GB free on the drive"
}

stage_finish() {   # <stage> <peak_rss_mb|NA> <note>
    local stage="$1" rss="$2" note="${3:-}" t1 disk1
    t1="$(date +%s)"
    disk1="$(project_bytes)"
    mkdir -p "$ROOT/logs"
    printf "stage\telapsed_s\tpeak_rss_mb\tdisk_before_gb\tdisk_after_gb\tnote\tfinished\n%s\t%d\t%s\t%s\t%s\t%s\t%s\n" \
        "$stage" "$((t1 - STAGE_T0))" "$rss" "$(gb "$STAGE_DISK0")" "$(gb "$disk1")" "$note" \
        "$(date +%Y-%m-%dT%H:%M:%S%z)" > "$ROOT/logs/$stage.resources.tsv"
    stage_mark_done "$stage"
    echo "$stage: done in $((t1 - STAGE_T0)) s, peak RSS ${rss} MB, project now $(gb "$disk1") GB"
}

env_python_exe() {
    local p
    for p in "$ROOT/env/python.exe" "$ROOT/env/bin/python"; do
        if [[ -x "$p" ]]; then echo "$p"; return; fi
    done
}

env_rscript_exe() {
    local p
    for p in "$ROOT/env/Scripts/Rscript.exe" "$ROOT/env/Lib/R/bin/Rscript.exe" "$ROOT/env/bin/Rscript"; do
        if [[ -x "$p" ]]; then echo "$p"; return; fi
    done
}

MEASURED_RSS="NA"
run_r_measured() {   # <label> <script.R> [args...]
    local label="$1"; shift
    local rs rc=0
    rs="$(env_rscript_exe)"
    if [[ -z "$rs" ]]; then echo "no Rscript in env/; run scripts/01_install.sh" >&2; return 1; fi
    "$ROOT/scripts/lib/in_env.sh" python "$ROOT/scripts/lib/measure.py" \
        --label "$label" --log "$(native_path "$ROOT/logs/measure.tsv")" -- "$(native_path "$rs")" "$@" || rc=$?
    MEASURED_RSS="$(awk -F'\t' -v l="$label" '$1 == l {v = $4} END {print (v == "" ? "NA" : v)}' "$ROOT/logs/measure.tsv")"
    return $rc
}

run_python_measured() {   # <label> <script> [args...]; peak RSS in MB ends up in MEASURED_RSS
    # measure.py gets the python executable, not in_env.sh, because Windows cannot start a shell script as a process
    # (GNU time does not exist on Windows either, which is why measure.py is there at all)
    local label="$1"; shift
    local py
    py="$(env_python_exe)"
    MEASURED_RSS="NA"
    if [[ -z "$py" ]]; then
        any_python "$@"
        return
    fi
    local rc=0
    "$ROOT/scripts/lib/in_env.sh" python "$ROOT/scripts/lib/measure.py" \
        --label "$label" --log "$(native_path "$ROOT/logs/measure.tsv")" -- "$(native_path "$py")" "$@" || rc=$?
    MEASURED_RSS="$(awk -F'\t' -v l="$label" '$1 == l {v = $4} END {print (v == "" ? "NA" : v)}' "$ROOT/logs/measure.tsv")"
    return $rc   # 05_pilot_rules.sh looks for exit code 10
}
