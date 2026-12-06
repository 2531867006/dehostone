@echo off
chcp 65001 >nul
rem DehostOne v1.0 - Windows launcher
rem Usage: dehostone.bat --r1 SAMPLE_R1.fq.gz --r2 SAMPLE_R2.fq.gz --out-dir result [--max-reads 200000]
rem All arguments are passed through unchanged to run_pipeline.py.
rem Example: dehostone.bat --r1 data\S1_R1.fq.gz --r2 data\S1_R2.fq.gz --out-dir result --max-reads 200000
python "%~dp0run_pipeline.py" %*
if errorlevel 1 pause
