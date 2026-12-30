$ErrorActionPreference='Stop'
Set-Location $PSScriptRoot
if(!(Test-Path postprocess-complete.txt)){throw 'Post-processing incomplete'}
$images=Get-ChildItem figures -Filter '*.png'
if($images.Count -lt 12 -or ($images | Where-Object Length -lt 1000)){throw 'Figure validation failed'}
if((git branch --show-current) -ne 'main' -or (git diff --cached --name-only)){throw 'Unexpected Git state'}
$docs=Split-Path $PSScriptRoot -Parent
$ledger=Get-ChildItem -LiteralPath $docs -File | Where-Object Name -like 'V3_MRF_*md'
if(@($ledger).Count -ne 1){throw 'Technical ledger path is ambiguous'}
$review=Join-Path $docs 'v3-phase8-G2'
git add -- $ledger.FullName "$review/near-wall-audit.md" "$review/near-wall-audit.py" "$review/yplus-branch-audit.csv" "$review/near-wall-branch-evidence.csv"
if($LASTEXITCODE){throw 'Staging preflight failed'}
$names=@('.gitattributes','.gitignore','actual-ranks.csv','branch.py','compare.py','comparison.csv',
 'continue-prepared.sh','fields.py','finish.ps1','monitor.py','mpi-benchmark.csv','checkpoint-65.txt',
 'README.md','report.py','run.sh','select-mpi.py','verify-results.py','views.py','publish.ps1',
 'wait-finish.ps1','run-status.md','near-wall-branch-evidence.csv','yplus-branch-audit.csv')
git add -- @names
if($LASTEXITCODE){throw 'Staging scripts and statistics failed'}
$small=Get-ChildItem -File | Where-Object Name -match '^G[012]-(701-750-(fields|tip|wall)|torque)\.csv$'
git add -- @($small.Name) @($images.FullName)
if($LASTEXITCODE){throw 'Staging figures failed'}
git diff --cached --check
if($LASTEXITCODE){throw 'Staged whitespace verification failed'}
$invalid=git diff --cached --name-only | Where-Object {$_ -notmatch '^documentation/' -or $_ -match '\.(msh|npy|npz|vtp|vtu)$'}
if($invalid){throw 'Unexpected file staged'}
git commit -m 'Complete V3 G2 comparison with matched near-wall diagnostics'
if($LASTEXITCODE){throw 'Git commit failed'}
$proxy=(Get-ItemProperty 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Internet Settings').ProxyServer
$argsGit=@('-c','http.sslBackend=openssl','-c','http.version=HTTP/1.1')
if($proxy -match '^(http://)?127\.0\.0\.1:\d+$'){$argsGit+=@('-c',"http.proxy=$proxy")}
git @argsGit push origin main
if($LASTEXITCODE){throw 'Git push failed'}
$head=git rev-parse HEAD
$remote=git @argsGit ls-remote origin refs/heads/main
if($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $head){throw 'Remote HEAD verification failed'}
Set-Content -LiteralPath 'remote-verified.txt' -Value $head
