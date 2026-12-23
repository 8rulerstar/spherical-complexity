#!/bin/bash
# Double-click (macOS) or ./run.command (Linux). Uses an installed mpmath 1.3.0, otherwise a local .venv.
cd "$(dirname "$0")" || exit 1
PY=python3
if ! python3 -c 'import mpmath,sys; sys.exit(mpmath.__version__!="1.3.0")' 2>/dev/null; then
  if ! .venv/bin/python -c 'import mpmath,sys; sys.exit(mpmath.__version__!="1.3.0")' 2>/dev/null; then
    python3 -m venv .venv && .venv/bin/python -m pip install -q -r requirements.txt || { echo "Setup failed."; exit 1; }
  fi
  PY=.venv/bin/python
fi
"$PY" verify.py "$@"
code=$?
[ -t 0 ] && read -r -p "Press Enter to close." _
exit $code
