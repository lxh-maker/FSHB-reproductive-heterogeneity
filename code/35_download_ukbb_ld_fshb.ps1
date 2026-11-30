param(
    [string]$OutputDirectory = "analysis_cache"
)

$ErrorActionPreference = "Stop"
$expectedBytes = [int64]785254203
$url = "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr11_29000001_32000001.npz"
$output = Join-Path $OutputDirectory "ukbb_ld_chr11_29000001_32000001.npz"
$chunkCount = 8
$chunkSize = [int64][Math]::Ceiling($expectedBytes / $chunkCount)
$processes = @()
$parts = @()

New-Item -ItemType Directory -Path $OutputDirectory -Force | Out-Null

for ($i = 0; $i -lt $chunkCount; $i++) {
    $start = [int64]$i * $chunkSize
    $end = [Math]::Min($expectedBytes - 1, $start + $chunkSize - 1)
    $part = Join-Path $OutputDirectory ("ukbb_ld_fshb.part{0:D2}" -f $i)
    $parts += $part
    $arguments = @(
        "-L", "--fail", "--retry", "3",
        "-r", "$start-$end",
        "--output", $part,
        $url
    )
    $processes += Start-Process -FilePath "curl.exe" -ArgumentList $arguments -WindowStyle Hidden -PassThru
}

$processes | Wait-Process
foreach ($process in $processes) {
    if ($process.ExitCode -ne 0) {
        throw "A curl range download failed with exit code $($process.ExitCode)."
    }
}

$destination = [System.IO.File]::Open($output, [System.IO.FileMode]::Create, [System.IO.FileAccess]::Write)
try {
    foreach ($part in $parts) {
        $source = [System.IO.File]::OpenRead($part)
        try {
            $source.CopyTo($destination)
        }
        finally {
            $source.Dispose()
        }
    }
}
finally {
    $destination.Dispose()
}

$actualBytes = (Get-Item -LiteralPath $output).Length
if ($actualBytes -ne $expectedBytes) {
    throw "Joined file size mismatch: expected $expectedBytes, observed $actualBytes."
}

Add-Type -AssemblyName System.IO.Compression.FileSystem
$archive = [System.IO.Compression.ZipFile]::OpenRead($output)
try {
    $entryNames = @($archive.Entries | ForEach-Object { $_.FullName })
}
finally {
    $archive.Dispose()
}
$expectedEntries = @("row.npy", "col.npy", "format.npy", "shape.npy", "data.npy")
if (@($expectedEntries | Where-Object { $_ -notin $entryNames }).Count -gt 0) {
    throw "The completed NPZ is missing expected sparse-matrix entries."
}

foreach ($part in $parts) {
    Remove-Item -LiteralPath $part -Force
}

Write-Output "Downloaded and verified $output ($actualBytes bytes)."
