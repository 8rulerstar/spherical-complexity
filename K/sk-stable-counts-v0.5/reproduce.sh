#!/bin/sh
set -eu
cd "$(dirname "$0")"
interpreter=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if ! "$interpreter" -B -c 'import flint, mpmath, numpy, scipy, sympy; from importlib.metadata import version; version("matplotlib")' >/dev/null 2>&1; then
    if [ ! -x build/venv/bin/python ]; then
        "$interpreter" -m venv build/venv
    fi
    interpreter=build/venv/bin/python
    "$interpreter" -m pip install --no-cache-dir --disable-pip-version-check -r requirements.txt
fi
exec "$interpreter" -B reproduce.py "$@"
