param(
    [Parameter(Mandatory=$true)][string]$Url,
    [Parameter(Mandatory=$true)][string]$Output,
    [Parameter(Mandatory=$true)][Int64]$Size,
    [int]$Parts = 16
)
$ErrorActionPreference = 'Stop'
$outAbs = [IO.Path]::GetFullPath($Output)
$partDir = "$outAbs.parts"
New-Item -ItemType Directory -Path $partDir -Force | Out-Null
$chunk = [int64][Math]::Ceiling($Size / [double]$Parts)
$jobs = @()
for ($i=0; $i -lt $Parts; $i++) {
    $start = [int64]$i * $chunk
    $end = [Math]::Min($Size - 1, $start + $chunk - 1)
    if ($start -ge $Size) { break }
    $part = Join-Path $partDir ("part_{0:D3}.bin" -f $i)
    $expected = $end - $start + 1
    if ((Test-Path -LiteralPath $part) -and ((Get-Item -LiteralPath $part).Length -eq $expected)) { continue }
    $args = @('-L','--retry','20','--retry-all-errors','--retry-delay','2','--connect-timeout','30','--max-time','3600','--range',"$start-$end",'-o',$part,$Url)
    $jobs += Start-Process -FilePath 'curl.exe' -ArgumentList $args -PassThru -WindowStyle Hidden
}
if ($jobs.Count -gt 0) { $jobs | Wait-Process }
for ($i=0; $i -lt $Parts; $i++) {
    $start = [int64]$i * $chunk
    $end = [Math]::Min($Size - 1, $start + $chunk - 1)
    if ($start -ge $Size) { break }
    $part = Join-Path $partDir ("part_{0:D3}.bin" -f $i)
    $expected = $end - $start + 1
    if (-not (Test-Path -LiteralPath $part)) { throw "Missing $part" }
    if ((Get-Item -LiteralPath $part).Length -ne $expected) { throw "Wrong size: $part" }
}
$dest = [IO.File]::Open($outAbs, [IO.FileMode]::Create, [IO.FileAccess]::Write, [IO.FileShare]::None)
try {
    for ($i=0; $i -lt $Parts; $i++) {
        $part = Join-Path $partDir ("part_{0:D3}.bin" -f $i)
        if (-not (Test-Path -LiteralPath $part)) { break }
        $src = [IO.File]::OpenRead($part)
        try { $src.CopyTo($dest) } finally { $src.Dispose() }
    }
} finally { $dest.Dispose() }
if ((Get-Item -LiteralPath $outAbs).Length -ne $Size) { throw 'Assembled file size mismatch' }
Write-Output "Complete: $outAbs ($Size bytes)"
