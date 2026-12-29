$ErrorActionPreference='Stop'
$here=$PSScriptRoot
Set-Location $here
if(!(Test-Path ../../case/v3-phase8-G1/base.foam)){throw 'G1 export incomplete'}
python fields.py G1
if($LASTEXITCODE){throw 'field analysis failed'}
python compare.py > summary.txt
if($LASTEXITCODE){throw 'comparison failed'}
python verify.py
if($LASTEXITCODE){throw 'verification failed'}
python mass-flux.py
if($LASTEXITCODE){throw 'wall flux check failed'}
& 'C:\Program Files\ParaView 6.2.0\bin\pvpython.exe' views.py *> log.views
if($LASTEXITCODE){throw 'visualization failed'}
& 'C:\Program Files\ParaView 6.2.0\bin\pvpython.exe' spatial.py
if($LASTEXITCODE){throw 'spatial comparison failed'}
python -c "import pathlib,xml.etree.ElementTree as E,csv; E.parse('compare.pvsm'); assert len(list(csv.DictReader(open('G1-tip.csv'))))==150; assert pathlib.Path('timeseries.png').stat().st_size>1000; assert len(list(pathlib.Path('.').glob('*.png')))>=24"
if($LASTEXITCODE){throw 'artifact check failed'}
Get-Content summary.txt
