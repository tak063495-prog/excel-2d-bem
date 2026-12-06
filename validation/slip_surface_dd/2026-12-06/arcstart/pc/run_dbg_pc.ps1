# arcstart: dbg_start (Case4 chord 0.25, end spacing 0.015625, arc-length, fix ON) on the PC, model built from scratch.
param([string]$Root, [int]$MaxSteps = 600, [string]$Kw = "")
$env:PYTHONPATH = Join-Path $Root "source\elastic_bem_unified"
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$env:MAX_STEPS = "$MaxSteps"; $env:KW = $Kw
$out = Join-Path $Root "results\dbg"
New-Item -ItemType Directory -Force -Path $out | Out-Null
Set-Location (Join-Path $Root "validation\slip_surface_dd\2026-12-06\d\e")
$tag = if ($Kw) { "nofix" } else { "fix" }
"start $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST" | Out-File -Encoding utf8 (Join-Path $out "dbg_start-$tag.log")
& python -u ..\..\arcstart\wrap_caps.py dbg_start.py *>> (Join-Path $out "dbg_start-$tag.log")
"end $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST" | Out-File -Append -Encoding utf8 (Join-Path $out "dbg_start-$tag.log")
