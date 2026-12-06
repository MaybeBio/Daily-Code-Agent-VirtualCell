param([string]$Files)
$Files = $Files -split ','
$ErrorActionPreference = "Stop"
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
  foreach ($file in $Files) {
    $full = (Resolve-Path $file).Path
    $pdf = [System.IO.Path]::ChangeExtension($full, ".pdf")
    $doc = $word.Documents.Open($full, $false, $true)
    try {
      $doc.Repaginate()
      $doc.ExportAsFixedFormat($pdf, 17)
      Write-Output "EXPORTED $pdf"
    } finally {
      $doc.Close($false)
    }
  }
} finally {
  $word.Quit()
  [System.Runtime.InteropServices.Marshal]::ReleaseComObject($word) | Out-Null
}
