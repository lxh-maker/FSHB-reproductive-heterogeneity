$ErrorActionPreference = 'Stop'

$projectRoot = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $projectRoot

$auditDir = Join-Path $projectRoot 'data\audit'
New-Item -ItemType Directory -Force -Path $auditDir | Out-Null

$oldRefined = Join-Path $projectRoot 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz'
$oldAudit = Join-Path $auditDir 'sentinel_mr_screen_refined_all_primary_pre_allele_correction.tsv.gz'
if (-not (Test-Path -LiteralPath $oldAudit)) {
    Copy-Item -LiteralPath $oldRefined -Destination $oldAudit
}

python 'scripts\00_parse_ukb_cis_matrix.py'
if ($LASTEXITCODE -ne 0) { throw 'Failed to regenerate corrected cis sentinels.' }

$precise = 'data\results\precise_pqtl_candidates_all_primary.csv'
$preciseCorrected = 'data\results\precise_pqtl_candidates_all_primary.corrected.csv'
python 'scripts\04_repair_ukb_ppp_alleles.py' inputs `
    --base-sentinels 'data\derived\ukb_ppp_cis_sentinels.csv' `
    --grch38-sentinels 'data\derived\ukb_ppp_cis_sentinels_grch38.csv' `
    --precise-input $precise `
    --precise-output $preciseCorrected
if ($LASTEXITCODE -ne 0) { throw 'Failed to repair pQTL input alleles.' }

$manifest = Import-Csv -LiteralPath 'data\disease_manifest.csv'
$primary = $manifest | Where-Object { $_.in_primary -eq 'true' }
foreach ($outcome in $primary) {
    $accession = $outcome.accession
    $raw = "data\derived\outcome_sparse_raw\${accession}_sparse.tsv.gz"
    $joined = "data\derived\sentinel_outcomes\${accession}.tsv.gz"
    $temporary = "${joined}.corrected"
    python 'scripts\00_join_sentinel_outcome.py' `
        --accession $accession `
        --exposure 'data\derived\ukb_ppp_cis_sentinels_grch38.csv' `
        --outcome $raw `
        --manifest 'data\disease_manifest.csv' `
        --output $temporary
    if ($LASTEXITCODE -ne 0) { throw "Failed to rebuild $accession." }
    Move-Item -LiteralPath $temporary -Destination $joined -Force
}

Rscript 'scripts\01_sentinel_screen.R' `
    'data\derived\sentinel_outcomes' `
    'data\results\sentinel_mr_screen.tsv.gz'
if ($LASTEXITCODE -ne 0) { throw 'Corrected sentinel screen failed.' }

python 'scripts\01_refine_precise_candidates.py' `
    --screen 'data\results\sentinel_mr_screen.tsv.gz' `
    --precise $preciseCorrected `
    --output 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
    --candidate-output 'data\results\precise_candidates_all_primary.csv'
if ($LASTEXITCODE -ne 0) { throw 'Corrected precise refinement failed.' }

python 'scripts\04_repair_ukb_ppp_alleles.py' audit `
    --old-screen $oldAudit `
    --new-screen 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
    --output 'data\audit\ukb_ppp_allele_direction_audit.csv'
if ($LASTEXITCODE -ne 0) { throw 'Allele correction audit failed.' }

Rscript 'scripts\02_sentinel_prioritize.R' `
    'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
    'data\results\sentinel_all_primary'
if ($LASTEXITCODE -ne 0) { throw 'Corrected prioritization failed.' }

Move-Item -LiteralPath $preciseCorrected -Destination $precise -Force
Copy-Item -LiteralPath 'data\results\sentinel_mr_screen_refined_all_primary.tsv.gz' `
    -Destination 'data\results\sentinel_mr_screen_refined.tsv.gz' -Force

Write-Output 'Allele correction pipeline completed successfully.'
