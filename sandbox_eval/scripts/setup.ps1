$ErrorActionPreference = "Stop"
$SandboxRoot = Resolve-Path (Join-Path $PSScriptRoot "..")
$VirtualEnvironment = Join-Path $SandboxRoot ".venv"

function Get-SystemPython {
    foreach ($candidate in @("py", "python3", "python")) {
        $command = Get-Command $candidate -ErrorAction SilentlyContinue
        if ($command) {
            if ($candidate -eq "py") { return @{ Program = "py"; Arguments = @("-3") } }
            return @{ Program = $candidate; Arguments = @() }
        }
    }
    throw "No Python interpreter found. Install Python 3.11 or newer from https://www.python.org/downloads/ and tick 'Add python.exe to PATH'."
}

if (-not (Test-Path $VirtualEnvironment)) {
    $SystemPython = Get-SystemPython
    & $SystemPython.Program @($SystemPython.Arguments + @("-m", "venv", $VirtualEnvironment))
    if ($LASTEXITCODE -ne 0) { throw "Could not create the virtual environment." }
}

$Python = Join-Path $VirtualEnvironment "Scripts\python.exe"
if (-not (Test-Path $Python)) { $Python = Join-Path $VirtualEnvironment "bin/python" }
if (-not (Test-Path $Python)) { throw "The virtual environment has no interpreter." }

& $Python --version
if ($LASTEXITCODE -ne 0) { throw "The virtual environment is not usable." }

Write-Host ""
Write-Host "Running the unit tests." -ForegroundColor Cyan
& $Python -m unittest discover -s (Join-Path $SandboxRoot "tests")
if ($LASTEXITCODE -ne 0) { throw "Unit tests failed. Do not publish until they pass." }

Write-Host ""
Write-Host "Evaluation environment is ready; no third-party packages are required." -ForegroundColor Green
Write-Host "Python: $Python"
