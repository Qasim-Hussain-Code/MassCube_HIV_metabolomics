#!/usr/bin/env bash
# run python, Rscript or any other program from env/ without conda activate
# usage: in_env.sh python|Rscript|prog args...
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENV="$ROOT/env"
if [[ ! -d "$ENV" ]]; then
    echo "in_env.sh: there is no environment at $ENV, so run scripts/01_install.sh first" >&2
    exit 1
fi
# on Windows, conda's Python and R only find their DLLs when Library/ is on the PATH
export PATH="$ENV:$ENV/Library/mingw-w64/bin:$ENV/Library/usr/bin:$ENV/Library/bin:$ENV/Scripts:$ENV/bin:$ENV/Lib/R/bin/x64:$PATH"
export CONDA_PREFIX="$ENV"
# keep the matplotlib and numba caches inside the project, so the disk check counts them too
export MPLCONFIGDIR="$ROOT/.cache/matplotlib"
export NUMBA_CACHE_DIR="$ROOT/.cache/numba"
export PYTHONDONTWRITEBYTECODE=1
prog="$1"; shift
case "$prog" in
    python)
        for p in "$ENV/python.exe" "$ENV/bin/python"; do [[ -x "$p" ]] && exec "$p" "$@"; done ;;
    Rscript)
        for p in "$ENV/Scripts/Rscript.exe" "$ENV/Lib/R/bin/Rscript.exe" "$ENV/bin/Rscript"; do [[ -x "$p" ]] && exec "$p" "$@"; done ;;
    *)
        exec "$prog" "$@" ;;
esac
echo "in_env.sh: $prog not found in $ENV" >&2
exit 1
