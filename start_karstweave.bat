@echo off
setlocal
cd /d "%~dp0" || goto failed

set "KARSTWEAVE_PYTHON=.venv\Scripts\python.exe"
set "KARSTWEAVE_BASE="
if exist "%KARSTWEAVE_PYTHON%" goto use_existing

call :find_base py.exe -3.11
if not defined KARSTWEAVE_BASE call :find_base py.exe -3.12
if not defined KARSTWEAVE_BASE (
    for /f "delims=" %%P in ('where.exe python.exe 2^>nul') do (
        if not defined KARSTWEAVE_BASE if /i not "%%~dpP"=="%LOCALAPPDATA%\Microsoft\WindowsApps\" call :find_base "%%P"
    )
)
if not defined KARSTWEAVE_BASE (
    echo No compatible Python found. Install 64-bit Python 3.11 or 3.12 with Tcl/Tk.
    goto failed
)
call :add_conda_dlls
echo Creating the KarstWeave environment with "%KARSTWEAVE_BASE%\python.exe"...
"%KARSTWEAVE_BASE%\python.exe" -m venv ".venv" || goto failed
goto check_dependencies

:use_existing
call :find_base "%KARSTWEAVE_PYTHON%"
if not defined KARSTWEAVE_BASE (
    echo The existing .venv could not start with a compatible Python. Move .venv aside and run this launcher again.
    goto failed
)
call :add_conda_dlls

:check_dependencies
if not exist ".venv\karstweave-requirements.txt" goto install
fc /b "requirements.txt" ".venv\karstweave-requirements.txt" >nul 2>&1
if errorlevel 1 goto install
goto launch

:install
echo Installing KarstWeave dependencies...
"%KARSTWEAVE_PYTHON%" -m pip install -r "requirements.txt" || goto failed
copy /y "requirements.txt" ".venv\karstweave-requirements.txt" >nul || goto failed

:launch
"%KARSTWEAVE_PYTHON%" "app.py" %* || goto failed
exit /b 0

:find_base
for /f "delims=" %%B in ('call %* -I -c "import sys, struct, tkinter, venv; sys.exit(1) if sys.version_info[:2] not in ((3, 11), (3, 12)) or struct.calcsize('P') != 8 else print(sys.base_prefix)" 2^>nul') do set "KARSTWEAVE_BASE=%%B"
exit /b 0

:add_conda_dlls
if exist "%KARSTWEAVE_BASE%\conda-meta\" set "PATH=%KARSTWEAVE_BASE%\Library\bin;%PATH%"
exit /b 0

:failed
echo KarstWeave could not start. See the messages above and README.md.
if /i not "%~1"=="--self-test" pause
exit /b 1
