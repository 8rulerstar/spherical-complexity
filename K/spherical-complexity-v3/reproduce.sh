#!/bin/sh
set -eu
cd "$(dirname "$0")"
interpreter=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1
mkdir -p build/tmp build/mpl
export TMPDIR="$PWD/build/tmp"
export MPLCONFIGDIR="$PWD/build/mpl"
if [ -n "${PYTHONOPTIMIZE:-}" ]; then
    echo "Unset PYTHONOPTIMIZE so every assertion runs." >&2
    exit 1
fi
if [ "${1:-}" != "--pdf-only" ] && ! "$interpreter" -B -c 'import flint, mpmath, numpy, scipy, matplotlib' >/dev/null 2>&1; then
    if [ ! -x build/venv/bin/python ]; then
        "$interpreter" -m venv build/venv
    fi
    interpreter=build/venv/bin/python
    "$interpreter" -m pip install --no-cache-dir --disable-pip-version-check -r requirements.txt
fi
exec "$interpreter" -B reproduce.py "$@"
