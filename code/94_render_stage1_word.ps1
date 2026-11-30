param([string]$InputDocx,[string]$OutputPdf)
$ErrorActionPreference='Stop'
$taskInputPath=(Resolve-Path -LiteralPath $InputDocx).Path
$taskOutputPath=[IO.Path]::GetFullPath($OutputPdf)
$word=$null; $document=$null; $initialCount=-1
try {
 $word=New-Object -ComObject Word.Application
 $initialCount=$word.Documents.Count
 if($initialCount -eq 0){$word.Visible=$false}
 $oldAlerts=$word.DisplayAlerts
 $word.DisplayAlerts=0
 $missing=[Type]::Missing
 $falseValue=$false; $trueValue=$true
 $document=$word.Documents.Open([ref]$taskInputPath,[ref]$falseValue,[ref]$trueValue,[ref]$falseValue)
 $document.Repaginate()
 $pages=$document.ComputeStatistics(2)
 $document.ExportAsFixedFormat($taskOutputPath,17)
 Write-Output ('WORD_PDF_EXPORTED pages='+$pages+' path='+$taskOutputPath)
} catch {
 Write-Output ('WORD_RENDER_ERROR '+$_.Exception.ToString())
 throw
} finally {
 $saveOption=0
 if($null -ne $document){$document.Close([ref]$saveOption);[void][Runtime.InteropServices.Marshal]::ReleaseComObject($document)}
 if($null -ne $word){
  $word.DisplayAlerts=$oldAlerts
  if($initialCount -eq 0){$word.Quit([ref]$saveOption)}
  [void][Runtime.InteropServices.Marshal]::ReleaseComObject($word)
 }
}
