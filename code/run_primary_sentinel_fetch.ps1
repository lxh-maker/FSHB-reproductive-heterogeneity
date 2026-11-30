$ErrorActionPreference = "Stop"

$projectRoot = Split-Path -Parent $PSScriptRoot
$manifestPath = Join-Path $projectRoot "data\disease_manifest.csv"
$outputDir = Join-Path $projectRoot "data\derived\sentinel_outcomes"
$rscript = "C:\R461\app\bin\x64\Rscript.exe"
$fetchScript = Join-Path $projectRoot "scripts\00_fetch_sentinel_outcomes.R"

New-Item -ItemType Directory -Force -Path $outputDir | Out-Null
$primary = Import-Csv -LiteralPath $manifestPath | Where-Object { $_.in_primary -eq "true" }

foreach ($outcome in $primary) {
    $output = Join-Path $outputDir ($outcome.accession + ".tsv.gz")
    if ((Test-Path -LiteralPath $output) -and (Get-Item -LiteralPath $output).Length -gt 20) {
        Write-Host "Skipping completed $($outcome.accession)"
        continue
    }
    Write-Host "Fetching $($outcome.accession): $($outcome.trait)"
    & $rscript $fetchScript $outcome.accession $output
    if ($LASTEXITCODE -ne 0) {
        throw "Fetch failed for $($outcome.accession)"
    }
}
