$ErrorActionPreference='Stop'
Set-Location $PSScriptRoot
while (!(Test-Path -LiteralPath 'run-complete.txt')) {
 if(Test-Path -LiteralPath 'run-stopped.txt'){throw (Get-Content run-stopped.txt -Raw)}
 Start-Sleep -Seconds 15
}
& .\finish.ps1
python report.py
if($LASTEXITCODE){throw 'Report generation failed'}
'Post-processing completed.' | Set-Content 'postprocess-complete.txt'
