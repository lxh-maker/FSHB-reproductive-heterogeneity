param(
    [string]$ProjectRoot = (Split-Path -Parent $PSScriptRoot)
)

$ErrorActionPreference = 'Stop'
$targets = @(
    [pscustomobject]@{ Protein = 'FGF5'; Chromosome = '4'; Archive = 'FGF5_P12034_OID20490_v1_Inflammation.tar' },
    [pscustomobject]@{ Protein = 'RSPO3'; Chromosome = '6'; Archive = 'RSPO3_Q9BXY4_OID21415_v1_Oncology.tar' },
    [pscustomobject]@{ Protein = 'TFPI'; Chromosome = '2'; Archive = 'TFPI_P10646_OID20388_v1_Cardiometabolic.tar' }
)

$rawRoot = Join-Path $ProjectRoot 'data\raw\ukb_ppp'
$missing = @($targets | Where-Object { -not (Test-Path -LiteralPath (Join-Path $rawRoot $_.Archive)) })
if ($missing.Count -gt 0) {
    Write-Error ("Missing UKB-PPP archives:`n" + (($missing | ForEach-Object { "- $($_.Archive)" }) -join "`n"))
    exit 2
}

Push-Location $ProjectRoot
try {
    foreach ($target in $targets) {
        Write-Host "Preparing $($target.Protein) chromosome pQTL..."
        & python 'scripts/12_extract_recurrent_pqtl_chromosome.py' '.' $target.Protein | Out-Host
        $archiveStem = [IO.Path]::GetFileNameWithoutExtension($target.Archive)
        $pqtlPath = Join-Path $rawRoot $archiveStem
        $pqtlPath = Join-Path $pqtlPath ("discovery_chr{0}_{1}.gz" -f $target.Chromosome, $archiveStem)
        if ($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $pqtlPath)) {
            throw "pQTL extraction failed for $($target.Protein)"
        }

        Write-Host "Running $($target.Protein) dual-window colocalization..."
        & Rscript 'scripts/13_recurrent_protein_coloc.R' '.' $target.Protein $pqtlPath
        if ($LASTEXITCODE -ne 0) {
            throw "Colocalization failed for $($target.Protein)"
        }
    }
}
finally {
    Pop-Location
}

Write-Host 'All recurrent non-FSHB colocalization analyses completed.'
