@echo off
setlocal
cd /d "%~dp0" || exit /b 1
set "PYTHONUTF8=1"
set "PYTHONDONTWRITEBYTECODE=1"
if exist ".venv\Scripts\python.exe" (
  ".venv\Scripts\python.exe" -B -X utf8 studio.py desktop --source-if-unbuilt %*
) else (
  python.exe -B -X utf8 studio.py desktop --source-if-unbuilt %*
)
if errorlevel 1 (
  echo See README.md for source setup or docs/development.md for desktop builds.
  pause
  exit /b 1
)
