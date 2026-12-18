# Creates an "EMSphInx Remote" shortcut on the Desktop and in the Start menu.
#   powershell -ExecutionPolicy Bypass -File make_shortcut.ps1
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$bat  = Join-Path $here "EMSphInx Remote.bat"
$ico  = Join-Path $here "..\icons\sphinx.ico"
$ws   = New-Object -ComObject WScript.Shell
foreach ($dir in @([Environment]::GetFolderPath("Desktop"), (Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs"))) {
	$lnk = $ws.CreateShortcut((Join-Path $dir "EMSphInx Remote.lnk"))
	$lnk.TargetPath = $bat
	$lnk.WorkingDirectory = $here
	$lnk.WindowStyle = 7  # minimized: the batch window closes at once anyway
	if (Test-Path $ico) { $lnk.IconLocation = (Resolve-Path $ico).Path }
	$lnk.Save()
	Write-Host "created: $($lnk.FullName)"
}
