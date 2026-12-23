@echo off
cd /d "%~dp0"
set PY=py -3
%PY% -c "import mpmath,sys; sys.exit(mpmath.__version__!=\"1.3.0\")" 2>nul && goto run
if not exist .venv\Scripts\python.exe %PY% -m venv .venv || goto fail
.venv\Scripts\python.exe -m pip install -q -r requirements.txt || goto fail
set PY=.venv\Scripts\python.exe
:run
%PY% verify.py %*
set CODE=%ERRORLEVEL%
pause
exit /b %CODE%
:fail
echo Setup failed.
pause
exit /b 1
