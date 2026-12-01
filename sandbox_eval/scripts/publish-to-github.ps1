<#
    Commit the evaluation package, push the branch, and open a pull request.

    Works whether you have direct push access to the upstream repository or
    only a fork. The correct remote is chosen automatically.
#>
param(
    [string]$ExpectedBranch = "aleena/sandbox-eval",
    [string]$Upstream = "xX-its-amit-Xx/functionfollowsform",
    [switch]$SkipConfirmation
)

$ErrorActionPreference = "Stop"
$SandboxRoot = Resolve-Path (Join-Path $PSScriptRoot "..")
$RepositoryRoot = Resolve-Path (Join-Path $SandboxRoot "..")
Set-Location $RepositoryRoot

function Invoke-Checked {
    param([string]$Program, [string[]]$Arguments)
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Program $($Arguments -join ' ') failed with exit code $LASTEXITCODE" }
}

if (-not (Test-Path ".git")) { throw "$RepositoryRoot is not a Git repository." }

$Branch = (git branch --show-current).Trim()
if ($Branch -in @("main", "master")) { throw "Refusing to publish directly from $Branch." }
if ($Branch -ne $ExpectedBranch) {
    throw "Expected branch $ExpectedBranch, but the current branch is $Branch."
}

$Python = Join-Path $SandboxRoot ".venv\Scripts\python.exe"
if (-not (Test-Path $Python)) { throw "Run .\sandbox_eval\scripts\setup.ps1 first." }

Write-Host "Running unit tests." -ForegroundColor Cyan
Invoke-Checked $Python @("-m", "unittest", "discover", "-s", (Join-Path $SandboxRoot "tests"))

Write-Host "Running the synthetic evaluation." -ForegroundColor Cyan
Invoke-Checked $Python @((Join-Path $SandboxRoot "run_example.py"))

Invoke-Checked "git" @("add", "--", "sandbox_eval")
$Staged = @(git diff --cached --name-only)
if (-not $Staged.Count) { throw "There are no evaluation changes to commit." }

$Blocked = $Staged | Where-Object {
    $_ -match "(^|/)data/private/|(^|/)private/|(^|/)\.env$|\.pem$|\.key$|(^|/)outputs/|(^|/)\.venv/"
}
if ($Blocked) {
    throw "Refusing to publish private or generated files: $($Blocked -join ', ')"
}

Write-Host ""
Write-Host "Files to publish:" -ForegroundColor Cyan
$Staged | ForEach-Object { Write-Host "  $_" }
Invoke-Checked "git" @("diff", "--cached", "--stat")

if (-not $SkipConfirmation) {
    $Confirmation = Read-Host "Type YES to commit, push, and open the pull request"
    if ($Confirmation -cne "YES") { throw "Publication cancelled." }
}

Invoke-Checked "git" @(
    "commit", "-m",
    "feat(eval): sandbox discovery evaluation with molecular reconstruction and credit curve"
)

# Decide where the branch goes.
$Viewer = (& gh api user --jq ".login").Trim()
$CanPush = $false
try {
    $CanPush = ((& gh api "repos/$Upstream" --jq ".permissions.push" 2>$null).Trim() -eq "true")
} catch {
    $CanPush = $false
}

if ($CanPush) {
    $PushRemote = "origin"
    $Head = $Branch
    Write-Host "You have push access to $Upstream." -ForegroundColor Green
} else {
    $Fork = "$Viewer/functionfollowsform"
    Write-Host "No push access to $Upstream; using your fork $Fork." -ForegroundColor Yellow
    & gh repo view $Fork *> $null
    if ($LASTEXITCODE -ne 0) {
        Invoke-Checked "gh" @("repo", "fork", $Upstream, "--remote=false", "--clone=false")
        Start-Sleep -Seconds 3
    }
    & git remote get-url fork *> $null
    if ($LASTEXITCODE -ne 0) {
        Invoke-Checked "git" @("remote", "add", "fork", "https://github.com/$Fork.git")
    }
    $PushRemote = "fork"
    $Head = "$Viewer`:$Branch"
}

Invoke-Checked "git" @("push", "-u", $PushRemote, $Branch)

$Base = (& gh api "repos/$Upstream" --jq ".default_branch").Trim()
if ($LASTEXITCODE -ne 0 -or -not $Base) {
    throw "The branch was pushed, but the default branch of $Upstream could not be determined."
}

$Body = @"
## Summary

Adds the evaluation harness for the MechanismBox sandbox.

- primary WHY metric: macro per-assay Spearman on sealed molecular readouts
- experimental efficiency: credit-performance curve at 0, 2, 5 and 10 credits
- WHICH tracks: lethal ranking (macro per-gene AUPRC) and LFC regression (macro per-protein Spearman)
- mechanism classification over the fixed ontology (macro F1 on supported classes)
- sandbox protocol integrity: ledger, budget, preregistration, post-result updates, sealed-pair leakage check
- independent notebook rubric scoring, five criteria, 0-2 each

## Validation

- 28 unit tests pass with the standard library only
- the synthetic fixture suite runs end to end
- private and generated files are excluded from the commit

## Caveats

The example data are a clearly labelled software fixture. They contain no
biological results, and no dataset has been joined or audited in this PR.
"@

Invoke-Checked "gh" @(
    "pr", "create",
    "--repo", $Upstream,
    "--base", $Base,
    "--head", $Head,
    "--title", "Add sandbox discovery evaluation harness",
    "--body", $Body
)

Write-Host ""
Write-Host "Branch pushed and pull request opened." -ForegroundColor Green
