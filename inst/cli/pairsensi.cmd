@echo off
setlocal
if /i "%LC_ALL%"=="C.UTF-8" set "LC_ALL="
if /i "%LC_ALL%"=="C.UTF8" set "LC_ALL="
if /i "%LC_CTYPE%"=="C.UTF-8" set "LC_CTYPE="
if /i "%LC_CTYPE%"=="C.UTF8" set "LC_CTYPE="
Rscript --vanilla "%~dp0pairsensi.R" %*
exit /b %errorlevel%
