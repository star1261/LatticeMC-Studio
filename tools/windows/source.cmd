@echo off
setlocal
chcp 65001 >nul
cd /d "%~dp0" || exit /b 1
set "PYTHONUTF8=1"
set "PYTHONDONTWRITEBYTECODE=1"
set "OPENBLAS_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
set "BLAS_NUM_THREADS=1"
title 晶格放疗工作台
if exist "%SystemDrive%\Python314\python.exe" (
    "%SystemDrive%\Python314\python.exe" -s -B -X utf8 "%~dp0server.py" %*
) else (
    python.exe -s -B -X utf8 "%~dp0server.py" %*
)
if errorlevel 1 (
    echo 工作台未能正常启动。请查看上方信息和本目录的中文说明。
    if "%~1"=="" pause
    exit /b 1
)
exit /b 0
