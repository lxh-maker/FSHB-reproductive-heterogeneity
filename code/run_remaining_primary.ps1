$ErrorActionPreference = 'Stop'

$projectRoot = Split-Path -Parent $PSScriptRoot
$resultsDir = Join-Path $projectRoot 'data\results'
$tempDir = Join-Path $projectRoot '_tmp\R'
$completionMarker = Join-Path $resultsDir 'background_all_primary.completed.txt'
$failureMarker = Join-Path $resultsDir 'background_all_primary.failed.txt'
$rscript = 'C:\R461\app\bin\x64\Rscript.exe'

New-Item -ItemType Directory -Force -Path $resultsDir | Out-Null
New-Item -ItemType Directory -Force -Path $tempDir | Out-Null
Remove-Item -LiteralPath $completionMarker -Force -ErrorAction SilentlyContinue
Remove-Item -LiteralPath $failureMarker -Force -ErrorAction SilentlyContinue

$env:TEMP = $tempDir
$env:TMP = $tempDir

try {
    Set-Location -LiteralPath $projectRoot

    python 'scripts\run_sparse_outcomes.py' `
        --tier primary `
        --workers 4 `
        --ranges-per-request 50
    if ($LASTEXITCODE -ne 0) { throw "Sparse outcome extraction failed with exit code $LASTEXITCODE" }

    & $rscript 'scripts\01_sentinel_screen.R'
    if ($LASTEXITCODE -ne 0) { throw "Sentinel screen failed with exit code $LASTEXITCODE" }

    python 'scripts\00_fetch_precise_pqtl.py' `
        --screen 'data\results\sentinel_mr_screen.tsv.gz' `
        --output 'data\results\precise_pqtl_candidates_all_primary.csv'
    if ($LASTEXITCODE -ne 0) { throw "Precise pQTL fetch failed with exit code $LASTEXITCODE" }

    python 'scripts\01_refine_precise_candidates.py' `
        --screen 'data\results\sentinel_mr_screen.tsv.gz' `
        --precise-pqtl 'data\results\precise_pqtl_candidates_all_primary.csv' `
        --output-screen 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
        --output-candidates 'data\results\precise_candidates_all_primary.csv'
    if ($LASTEXITCODE -ne 0) { throw "Candidate refinement failed with exit code $LASTEXITCODE" }

    Copy-Item -LiteralPath 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
        -Destination 'data\results\sentinel_mr_screen_refined.tsv.gz' -Force

    & $rscript 'scripts\02_sentinel_prioritize.R' `
        'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
        'data\results\sentinel_all_primary'
    if ($LASTEXITCODE -ne 0) { throw "Protein prioritization failed with exit code $LASTEXITCODE" }

    $joinedCount = (Get-ChildItem -LiteralPath 'data\derived\sentinel_outcomes' `
        -Filter '*.tsv.gz' -File).Count
    @(
        "completed=$(Get-Date -Format o)"
        "joined_outcomes=$joinedCount"
    ) | Set-Content -LiteralPath $completionMarker -Encoding utf8
}
catch {
    @(
        "failed=$(Get-Date -Format o)"
        "message=$($_.Exception.Message)"
        "position=$($_.InvocationInfo.PositionMessage)"
    ) | Set-Content -LiteralPath $failureMarker -Encoding utf8
    throw
}
