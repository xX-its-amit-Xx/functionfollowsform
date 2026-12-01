<#
    Score real evaluation files. Every argument is optional except an output
    directory default; supply only the stages you have data for.
#>
param(
    [string]$Stage1Truth = "",
    [string]$Stage1Predictions = "",
    [string]$Stage2Truth = "",
    [string]$Stage2Predictions = "",
    [string]$Stage3Truth = "",
    [string]$Stage3Predictions = "",
    [string]$MolecularTruth = "",
    [string]$MolecularPredictions = "",
    [string]$AdaptiveCheckpoints = "",
    [string]$RandomCheckpoints = "",
    [string]$NoOracleCheckpoints = "",
    [string]$NotebookJudgment = "",
    [string]$Ledger = "",
    [string]$Notebook = "",
    [string]$SealedPairs = "",
    [string]$OutputDirectory = "",
    [Nullable[double]]$LethalThreshold = $null,
    [int]$Budget = 10
)

$ErrorActionPreference = "Stop"
$SandboxRoot = Resolve-Path (Join-Path $PSScriptRoot "..")
$Python = Join-Path $SandboxRoot ".venv\Scripts\python.exe"
if (-not $OutputDirectory) { $OutputDirectory = Join-Path $SandboxRoot "outputs\evaluation" }
if (-not (Test-Path $Python)) { throw "Run .\sandbox_eval\scripts\setup.ps1 first." }
New-Item -ItemType Directory -Force $OutputDirectory | Out-Null

function Invoke-Evaluation {
    param([string]$Script, [string[]]$Arguments)
    & $Python @((Join-Path $SandboxRoot "evaluation\$Script") + $Arguments)
    if ($LASTEXITCODE -ne 0) { throw "$Script failed." }
}

if ($Stage1Truth -and $Stage1Predictions) {
    $Arguments = @(
        "--truth", $Stage1Truth,
        "--predictions", $Stage1Predictions,
        "--output", (Join-Path $OutputDirectory "stage1.json")
    )
    if ($null -ne $LethalThreshold) { $Arguments += @("--lethal-threshold", "$LethalThreshold") }
    Invoke-Evaluation "stage1.py" $Arguments
}

if ($Stage2Truth -and $Stage2Predictions) {
    Invoke-Evaluation "stage2.py" @(
        "--truth", $Stage2Truth,
        "--predictions", $Stage2Predictions,
        "--output", (Join-Path $OutputDirectory "stage2.json")
    )
}

if ($Stage3Truth -and $Stage3Predictions) {
    Invoke-Evaluation "stage3.py" @(
        "--truth", $Stage3Truth,
        "--predictions", $Stage3Predictions,
        "--output", (Join-Path $OutputDirectory "stage3.json")
    )
}

if ($MolecularTruth -and $MolecularPredictions) {
    Invoke-Evaluation "molecular.py" @(
        "--truth", $MolecularTruth,
        "--predictions", $MolecularPredictions,
        "--output", (Join-Path $OutputDirectory "molecular.json")
    )
}

if ($MolecularTruth -and $AdaptiveCheckpoints) {
    $Arguments = @("--truth", $MolecularTruth, "--run", "adaptive:$AdaptiveCheckpoints")
    if ($RandomCheckpoints) { $Arguments += @("--run", "random:$RandomCheckpoints") }
    if ($NoOracleCheckpoints) { $Arguments += @("--run", "no_oracle:$NoOracleCheckpoints") }
    $Arguments += @("--baseline", "random", "--output", (Join-Path $OutputDirectory "credit-curve.json"))
    Invoke-Evaluation "credit_curve.py" $Arguments
}

if ($NotebookJudgment) {
    Invoke-Evaluation "score_notebook.py" @(
        "--judgment", $NotebookJudgment,
        "--output", (Join-Path $OutputDirectory "notebook-score.json")
    )
}

if ($Ledger -and $Notebook) {
    $Arguments = @(
        "--ledger", $Ledger,
        "--notebook", $Notebook,
        "--budget", "$Budget",
        "--output", (Join-Path $OutputDirectory "trace-validation.json")
    )
    if ($SealedPairs) { $Arguments += @("--sealed-pairs", $SealedPairs) }
    Invoke-Evaluation "validate_trace.py" $Arguments
}

Write-Host ""
Write-Host "Evaluation complete: $OutputDirectory" -ForegroundColor Green
