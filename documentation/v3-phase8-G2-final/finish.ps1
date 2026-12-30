$ErrorActionPreference='Stop'
Set-Location $PSScriptRoot
if(!(Test-Path run-complete.txt)){throw 'Run or archive incomplete'}
$cases=@('v3-phase7-A0','v3-phase8-G1','v3-phase8-G2-final')
for($i=0;$i -lt 3;$i++){
 python fields.py "G$i" "../../case/$($cases[$i])" 701 750
 if($LASTEXITCODE){throw "Field analysis G$i failed"}
}
python branch.py
if($LASTEXITCODE){throw 'Wall analysis failed'}
python compare.py
if($LASTEXITCODE){throw 'Comparison failed'}
& 'C:\Program Files\ParaView 6.2.0\bin\pvpython.exe' views.py *> log.views
if($LASTEXITCODE){throw 'ParaView rendering failed'}
