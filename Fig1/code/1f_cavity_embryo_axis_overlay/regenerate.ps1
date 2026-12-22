$ErrorActionPreference = 'Stop'
$pythonExe = '<local>/python.exe'
$rscriptExe = '<local>/Rscript.exe'
$dependencyPath = '<local>/python-libs'
$previousPythonPath = $env:PYTHONPATH
$previousPythonEncoding = $env:PYTHONIOENCODING
Push-Location -LiteralPath $PSScriptRoot
try {
    $env:PYTHONPATH = if ($previousPythonPath) { "$dependencyPath;$previousPythonPath" } else { $dependencyPath }
    $env:PYTHONIOENCODING = 'utf-8'
    & $pythonExe (Join-Path $PSScriptRoot 'preprocess_for_R.py')
    if ($LASTEXITCODE -ne 0) { throw 'Python preprocessing failed.' }
    # Relative ASCII paths also work with R sessions using a non-UTF-8 locale.
    & $rscriptExe --vanilla 'plot_axis_overlay.R' 'data_for_R' '.'
    if ($LASTEXITCODE -ne 0) { throw 'R figure export failed.' }
} finally {
    $env:PYTHONPATH = $previousPythonPath
    $env:PYTHONIOENCODING = $previousPythonEncoding
    Pop-Location
}
