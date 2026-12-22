param(
    [string]$EnvironmentName = "scDRBench_env"
)

$ErrorActionPreference = "Stop"
$ProjectRoot = Split-Path -Parent $PSScriptRoot
$EnvironmentFile = Join-Path $ProjectRoot "environments\main.yml"

if (-not (Get-Command conda -ErrorAction SilentlyContinue)) {
    throw "conda was not found on PATH. Install Miniconda/Miniforge first."
}

conda env create --name $EnvironmentName --file $EnvironmentFile
if ($LASTEXITCODE -ne 0) {
    throw "conda env create failed with exit code $LASTEXITCODE"
}

Write-Host "Environment created. Verify it with:"
Write-Host "conda run -n $EnvironmentName python `"$ProjectRoot\cli.py`" doctor --methods ''"
Write-Host "conda run -n $EnvironmentName python `"$ProjectRoot\tests\smoke_test.py`""
