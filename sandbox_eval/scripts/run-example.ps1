$ErrorActionPreference = "Stop"
$SandboxRoot = Resolve-Path (Join-Path $PSScriptRoot "..")
$Python = Join-Path $SandboxRoot ".venv\Scripts\python.exe"

if (-not (Test-Path $Python)) {
    throw "Run .\sandbox_eval\scripts\setup.ps1 first."
}

& $Python (Join-Path $SandboxRoot "run_example.py")
if ($LASTEXITCODE -ne 0) { throw "Synthetic evaluation failed." }

Write-Host ""
Write-Host "Synthetic example passed." -ForegroundColor Green
