# arcstart (2026-12-06): Windows runner equivalent to dense_reference/run_case.sh (same env/arguments) for Winmax2_2023.
# usage: powershell -File run_d2_pc.ps1 -Root <extracted root> -Case Case1 -Chord 0.03125 -Control arclength -Threads 4 -Tag fix
param([string]$Root, [string]$Case, [string]$Chord, [string]$Control = "arclength", [int]$Threads = 1, [string]$Tag = "fix", [int]$MaxSteps = 600)
$ErrorActionPreference = "Stop"
$src = if ($Case -eq "Case3") { "k0-A-local-shear" } else { "b1-refined" }
$out = Join-Path $Root "results\$Case\ch$Chord-$Control-$Tag"
if (Test-Path (Join-Path $out "d2.json")) { throw "$out\d2.json exists (data is never overwritten)" }
New-Item -ItemType Directory -Force -Path $out | Out-Null
Remove-Item Env:PIVOT_MARCH -ErrorAction SilentlyContinue
Remove-Item Env:INTERFACE_SPACING -ErrorAction SilentlyContinue
$env:PYTHONPATH = Join-Path $Root "source\elastic_bem_unified"
$env:SPACING = "0.25"; $env:END_SPACING = "0.0625"; $env:GRADING = "0.5"; $env:CHORD = $Chord; $env:CONTROL = $Control
$env:GRAVITY_WORKERS = "1"; $env:PLATEAU_TOL = "1e-9"; $env:MECH = "1"; $env:MAX_STEPS = "$MaxSteps"; $env:THREADS = "$Threads"
$env:DUMP_DIR = $out
$env:OMP_NUM_THREADS = "$Threads"; $env:OPENBLAS_NUM_THREADS = "$Threads"; $env:MKL_NUM_THREADS = "$Threads"
Get-Content (Join-Path $Root "COMMIT.txt") | Set-Content (Join-Path $out "commit.txt")
$d = Join-Path $Root "validation\slip_surface_dd\2026-12-06\d"
Set-Location $d
"start $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST" | Out-File -Encoding utf8 (Join-Path $out "run.log")
& python -u run_d2_dd.py $Case $src circle mc_cap (Join-Path $out "d2.json") *>> (Join-Path $out "run.log")
"end $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST exit $LASTEXITCODE" | Out-File -Append -Encoding utf8 (Join-Path $out "run.log")
