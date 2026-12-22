# Fig. 3d in place: recolour Marchantia dots to the std_y-corrected Epibasal/Hypobasal labels; replace the 18 Arabidopsis
# (4-cell) dots by the 32 8-cell third-division events. Everything else in the panel is left as it is.
$f = "<local>/Fig3_assembled_editable.pptx"
$work = "<local>/fig5-draft-20261020"
$cm = 72/2.54
$U = Get-Content "$work\f3d_update.json" -Raw | ConvertFrom-Json
$pp = [Runtime.InteropServices.Marshal]::GetActiveObject('PowerPoint.Application')
$p = $null; foreach ($q in @($pp.Presentations)) { if ($q.FullName -eq $f) { $p = $q } }
$open = $null -ne $p; if ($open -and -not $p.Saved) { "Fig3 has unsaved edits: stopping"; exit 1 }; if (-not $open) { $p = $pp.Presentations.Open($f, 0, 0, 0) }
$s = $p.Slides(1); $g = $s.Shapes("Fig3 panel d")
$item = @{}; foreach ($x in $g.GroupItems) { $item[$x.Name] = $x }
$ref = @{ "Epibasal" = $item["116_scatter_dot"]; "Hypobasal" = $item["118_scatter_dot"] }       # legend dots carry the style
$n = 0; foreach ($r in @($U.recolour)) { $x = $item[$r.shape]; $src = $ref[$r.to]
  $x.Fill.ForeColor.RGB = $src.Fill.ForeColor.RGB; $x.Fill.Transparency = $src.Fill.Transparency
  if ($src.Line.Visible) { $x.Line.ForeColor.RGB = $src.Line.ForeColor.RGB }; $n++ }
"recoloured $n"
$green = $item["120_scatter_dot"]; $gc = $green.Fill.ForeColor.RGB
$del = @(); foreach ($x in $g.GroupItems) { if ($x.Type -eq 1 -and $x.AutoShapeType -eq 9 -and $x.Fill.ForeColor.RGB -eq $gc -and $x.Name -ne "120_scatter_dot") { $del += $x.Name } }
foreach ($nm in $del) { $g.GroupItems.Item($nm).Delete() }
"deleted old Arabidopsis dots: $($del.Count)"
$names = @(); $k = 0
foreach ($e in @($U.new_at)) { $k++; $d = $green.Duplicate(); $d = $d.Item(1)
  $d.Left = [single]($e.cx*$cm - $d.Width/2); $d.Top = [single]($e.cy*$cm - $d.Height/2); $d.Name = "Fig3 d At 8-cell third division $k"; $names += $d.Name }
$ng = $s.Shapes.Range([string[]]$names).Group(); $ng.Name = "Fig3 d Arabidopsis 8-cell points"
"added $k Arabidopsis dots"
$p.Save(); $p.Slides(1).Export((Split-Path $f) + "\Fig3_preview.png", "PNG", 1916, [int](1916*$p.PageSetup.SlideHeight/$p.PageSetup.SlideWidth)); if (-not $open) { $p.Close() }
