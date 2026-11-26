#!/usr/bin/env bash
# set up project.conf for this computer
# every other stage reads its threads, RAM and disk settings from there
# usage: bash scripts/00_configure.sh [--threads N] [--ram GB] [--disk GB] [--yes] [--force]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONF="$ROOT/project.conf"
THREADS=""
RAM_GB=""
DISK_GB=""
YES=0
FORCE=0

################## read the options ##################
while [[ $# -gt 0 ]]; do
    case "$1" in
        --threads) THREADS="$2"; shift 2 ;;
        --ram)     RAM_GB="$2"; shift 2 ;;
        --disk)    DISK_GB="$2"; shift 2 ;;
        --yes)     YES=1; shift ;;
        --force)   FORCE=1; shift ;;
        --help|-h) echo "usage: bash scripts/00_configure.sh [--threads N] [--ram GB] [--disk GB] [--yes] [--force]"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

# nothing to do if project.conf is already there and no new values were given
if [[ -f "$CONF" && $FORCE -eq 0 && -z "$THREADS$RAM_GB$DISK_GB" ]]; then
    echo "00_configure: project.conf is already there, so there is nothing to do (use --force to write a new one)"
    exit 0
fi

################## check this computer ##################
# number of threads
detect_threads() {
    if command -v nproc >/dev/null 2>&1; then nproc
    elif command -v sysctl >/dev/null 2>&1; then sysctl -n hw.ncpu
    else echo 2; fi
}

# installed RAM in GB, on Linux, Windows or macOS
detect_ram_gb() {
    # Git Bash on Windows has no /proc/meminfo, so there we ask Windows
    if [[ -r /proc/meminfo ]]; then
        awk '/MemTotal/ {printf "%d", $2 / 1024 / 1024 + 0.5}' /proc/meminfo
    elif command -v powershell.exe >/dev/null 2>&1; then
        powershell.exe -NoProfile -Command \
            "[int][math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory / 1GB)" | tr -d '\r'
    elif command -v sysctl >/dev/null 2>&1; then
        echo $(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 ))
    else
        echo 8
    fi
}

# free space in GB on the drive the project is on
detect_disk_gb() {
    df -Pk "$ROOT" | awk 'NR==2 {printf "%d", $4 / 1024 / 1024}'
}

DET_THREADS="$(detect_threads)"
DET_RAM="$(detect_ram_gb)"
DET_DISK="$(detect_disk_gb)"

# values given on the command line are used instead of the detected ones
THREADS="${THREADS:-$DET_THREADS}"
RAM_GB="${RAM_GB:-$DET_RAM}"
DISK_GB="${DISK_GB:-$DET_DISK}"

if (( DISK_GB > DET_DISK )); then
    echo "00_configure: --disk is $DISK_GB GB, but there are only $DET_DISK GB free on this drive" >&2
    exit 1
fi

################## memory and disk limits ##################
# keep 2 GB of RAM for the system and other programs
# on our 16 GB laptop this leaves 14 GB
PLAN_RAM_GB="$(awk -v r="$RAM_GB" 'BEGIN {v = r - 2; if (v < 2) v = 2; printf "%d", v}')"

# the --disk size counts the whole project folder, including env/ and the caches
# each stage stops 0.5 GB before the project reaches it
DISK_CEILING_GB="$(awk -v d="$DISK_GB" 'BEGIN {printf "%.1f", d - 0.5}')"

################## write project.conf ##################
cat <<EOF
00_configure: this computer has
  threads : $DET_THREADS (using $THREADS)
  RAM     : $DET_RAM GB (using $RAM_GB, peak memory should stay under $PLAN_RAM_GB GB)
  disk    : $DET_DISK GB free (the project may use $DISK_GB GB, stages stop at $DISK_CEILING_GB GB)
EOF

# ask first, unless --yes was given
if [[ $YES -eq 0 ]]; then
    read -r -p "Write these values to project.conf? [y/N] " ans
    case "$ans" in y|Y|yes|YES) ;; *) echo "nothing written"; exit 1 ;; esac
fi

cat > "$CONF" <<EOF
# written by scripts/00_configure.sh on $(date -u +%Y-%m-%dT%H:%M:%SZ)
# every stage reads this file, so to change it run 00_configure.sh again with --force
PROJECT_ROOT="$ROOT"
THREADS=$THREADS
RAM_GB=$RAM_GB
PLAN_RAM_GB=$PLAN_RAM_GB
DISK_GB=$DISK_GB
DISK_CEILING_GB=$DISK_CEILING_GB
FREE_FLOOR_GB=2
SEED=20261109
# 01_install.sh fills these in
CONDA_EXE_PATH=""
ENV_PREFIX=""
PYTHON=""
RSCRIPT=""
TRFP=""
EOF

echo "00_configure: wrote $CONF"
