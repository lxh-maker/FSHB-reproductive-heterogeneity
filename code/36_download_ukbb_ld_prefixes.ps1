param(
    [string]$OutputDirectory = "analysis_cache"
)

$ErrorActionPreference = "Stop"
$url = "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr11_30000001_33000001.npz"
$specifications = @(
    @{ Name = "col"; Start = [int64]692121; Bytes = [int64]8000000; Chunks = 12 },
    @{ Name = "data"; Start = [int64]186162916; Bytes = [int64]25000000; Chunks = 12 }
)

New-Item -ItemType Directory -Path $OutputDirectory -Force | Out-Null
$jobs = @()

foreach ($spec in $specifications) {
    $chunkSize = [int64][Math]::Ceiling($spec.Bytes / $spec.Chunks)
    $parts = @()
    for ($i = 0; $i -lt $spec.Chunks; $i++) {
        $relativeStart = [int64]$i * $chunkSize
        if ($relativeStart -ge $spec.Bytes) { break }
        $relativeEnd = [Math]::Min($spec.Bytes - 1, $relativeStart + $chunkSize - 1)
        $absoluteStart = $spec.Start + $relativeStart
        $absoluteEnd = $spec.Start + $relativeEnd
        $part = Join-Path $OutputDirectory ("ukbb_ld_overlap_{0}.part{1:D2}" -f $spec.Name, $i)
        $parts += $part
        $arguments = @(
            "-L", "--fail", "--retry", "3",
            "-r", "$absoluteStart-$absoluteEnd",
            "--output", $part,
            $url
        )
        $process = Start-Process -FilePath "curl.exe" -ArgumentList $arguments -WindowStyle Hidden -PassThru
        $jobs += [pscustomobject]@{ Process = $process; Name = $spec.Name; Part = $part }
    }
    $spec.Parts = $parts
}

$jobs.Process | Wait-Process
foreach ($job in $jobs) {
    if ($job.Process.ExitCode -ne 0) {
        throw "Range download $($job.Part) failed with exit code $($job.Process.ExitCode)."
    }
}

foreach ($spec in $specifications) {
    $output = Join-Path $OutputDirectory ("ukbb_ld_overlap_{0}_prefix.bin" -f $spec.Name)
    $destination = [System.IO.File]::Open($output, [System.IO.FileMode]::Create, [System.IO.FileAccess]::Write)
    try {
        foreach ($part in $spec.Parts) {
            $source = [System.IO.File]::OpenRead($part)
            try { $source.CopyTo($destination) } finally { $source.Dispose() }
        }
    }
    finally {
        $destination.Dispose()
    }
    $actual = (Get-Item -LiteralPath $output).Length
    if ($actual -ne $spec.Bytes) {
        throw "$($spec.Name) prefix size mismatch: expected $($spec.Bytes), observed $actual."
    }
    foreach ($part in $spec.Parts) { Remove-Item -LiteralPath $part -Force }
    Write-Output "Downloaded $output ($actual bytes)."
}
