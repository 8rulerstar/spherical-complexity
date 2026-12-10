#!/bin/sh
# Verify hashes, rerun the short checks, check the long certificate logs, build the PDF.
# Set PYTHON to choose an interpreter, and PYTHON_MP for the mpmath/sympy jobs if it differs.
# If PYTHON lacks the packages, a local venv is created in build/venv (needs network access for pip).
set -eu
cd "$(dirname "$0")"
interpreter=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PYTHONOPTIMIZE
mods='numpy, scipy'
[ -n "${PYTHON_MP:-}" ] || mods='mpmath, numpy, scipy, sympy'
if ! "$interpreter" -B -c "import $mods" >/dev/null 2>&1; then
    if [ ! -x build/venv/bin/python ]; then
        mkdir -p build
        "$interpreter" -m venv build/venv
        build/venv/bin/python -m pip install --no-cache-dir --disable-pip-version-check -r requirements.txt
    fi
    interpreter=build/venv/bin/python
fi
exec "$interpreter" -B reproduce.py "$@"
