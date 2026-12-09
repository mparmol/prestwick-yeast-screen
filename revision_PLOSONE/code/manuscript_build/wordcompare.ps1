param(
  [string]$Orig = "D:\Projects\Proyecto_curvas\Continuacion_2026\Revision_PLOSONE\manuscript\build\Original_as_submitted.docx",
  [string]$Rev  = "D:\Projects\Proyecto_curvas\Continuacion_2026\Revision_PLOSONE\manuscript\build\Manuscript.docx",
  [string]$Out  = "D:\Projects\Proyecto_curvas\Continuacion_2026\Revision_PLOSONE\manuscript\build\Revised_Manuscript_with_Track_Changes.docx",
  [string]$Log  = "D:\Projects\Proyecto_curvas\Continuacion_2026\Revision_PLOSONE\manuscript\build\wordcompare.log"
)
"start $(Get-Date)" | Out-File $Log
$w = New-Object -ComObject Word.Application
$w.Visible = $false; $w.DisplayAlerts = 0
try {
  $o = $w.Documents.Open($Orig, $false, $true, $false)
  $r = $w.Documents.Open($Rev, $false, $true, $false)
  "opened both" | Out-File $Log -Append
  $o.TrackRevisions = $false; $r.TrackRevisions = $false
  # Destination 2 = new document; Granularity 1 = word level; CompareFormatting false
  $c = $w.CompareDocuments($o, $r, 2, 1, $false, $true, $false, $true, $true, $true, $true, $true, $true, $true, "Marcos Parras-Molto", $true)
  "compared: revisions=$($c.Revisions.Count)" | Out-File $Log -Append
  $c.SaveAs2($Out, 16)
  "saved" | Out-File $Log -Append
  $c.Close(0); $o.Close(0); $r.Close(0)
} catch { "ERROR: $($_.Exception.Message)" | Out-File $Log -Append }
finally { $w.Quit(); "quit $(Get-Date)" | Out-File $Log -Append }
