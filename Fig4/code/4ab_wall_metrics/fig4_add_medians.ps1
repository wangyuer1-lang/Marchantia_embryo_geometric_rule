# Add median lines to Fig. 4b,c in place (positions from fig4_bc_medians.py); colour and dash copied from each curve,
# weight 2/3 of the curve as in Fig. 5. Existing median lines (re-runs) are replaced.
$dir  = "<local>/assembled_20261007"
$work = "<local>/fig5-draft-20261020"
$cm = 72/2.54
$M = Get-Content "$work\fig4_bc_medians.json" -Raw | ConvertFrom-Json
$pp = [Runtime.InteropServices.Marshal]::GetActiveObject('PowerPoint.Application')
$p = $pp.Presentations.Open("$dir\Fig4_assembled_editable.pptx", 0, 0, 0)
$s = $p.Slides(1)
for ($i = $s.Shapes.Count; $i -ge 1; $i--) { if ($s.Shapes($i).Name -like "Fig4 ? | median *") { $s.Shapes($i).Delete() } }
$curve = @{}
function walk($sh) { foreach ($x in $sh) { if ($x.Type -eq 6) { walk $x.GroupItems } elseif ($x.Name -like "Fig4 ? | recomputed * | line") { $curve[$x.Name] = $x } } }
walk $s.Shapes
foreach ($e in @($M)) { $c = $curve["Fig4 $($e.panel) | recomputed $($e.group) | line"]
  $l = $s.Shapes.AddLine([single]($e.x*$cm), [single]($e.y_bottom*$cm), [single]($e.x*$cm), [single]($e.y_top*$cm))
  $l.Line.ForeColor.RGB = $c.Line.ForeColor.RGB; $l.Line.Weight = [single]($c.Line.Weight * 2/3); $l.Line.DashStyle = $c.Line.DashStyle
  $l.Name = "Fig4 $($e.panel) | median $($e.group)"
  "{0}: x {1:N3} cm, top {2:N3} cm, colour {3:X6}, weight {4:N2} pt" -f $l.Name, $e.x, $e.y_top, $c.Line.ForeColor.RGB, $l.Line.Weight }
$p.Save()
$p.Slides(1).Export("$dir\Fig4_preview.png", "PNG", 1916, [int](1916*$p.PageSetup.SlideHeight/$p.PageSetup.SlideWidth))
$p.Close()
