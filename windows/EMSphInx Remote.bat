@echo off
rem Start EMSphInx Remote on Windows: runs the app in the background and opens it in your browser.
setlocal
set "HERE=%~dp0"
set "APP=%HERE%..\mac\emsphinx_remote.py"
where pyw >nul 2>nul && (start "" pyw -3 "%APP%" & exit /b 0)
where pythonw >nul 2>nul && (start "" pythonw "%APP%" & exit /b 0)
echo EMSphInx Remote needs Python 3. Install it from https://www.python.org/downloads/windows/
echo (tick "Add python.exe to PATH"), then start this file again.
pause
exit /b 1
