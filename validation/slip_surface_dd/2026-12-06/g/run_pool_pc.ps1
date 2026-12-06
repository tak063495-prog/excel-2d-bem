# T-9 Windows launcher (Winmax2_2023): powershell -File run_pool_pc.ps1 -Root <extracted root> -Jobs <jobs.txt> -Out <outdir> -N 12
param([string]$Root, [string]$Jobs, [string]$Out, [int]$N = 12)
$env:PYTHONPATH = Join-Path $Root "source\elastic_bem_unified"
$env:SPACING = $(if ($env:T9_SPACING) { $env:T9_SPACING } else { "0.5" }); $env:END_SPACING = "0.0625"; $env:GRADING = "0.5"; $env:PLATEAU_TOL = "1e-9"; $env:MAX_STEPS = $(if ($env:T9_MAX_STEPS) { $env:T9_MAX_STEPS } else { "400" })
$env:THREADS = "1"; $env:GRAVITY_WORKERS = "1"; $env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
New-Item -ItemType Directory -Force -Path $Out | Out-Null
Set-Location (Join-Path $Root "validation\slip_surface_dd\2026-12-06\g")
"start $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST commit $(Get-Content (Join-Path $Root 'COMMIT.txt'))" | Out-File -Encoding utf8 (Join-Path $Out "pool.log")
& python -u run_g_pool.py $Jobs $Out $N *>> (Join-Path $Out "pool.log")
"end $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') JST exit $LASTEXITCODE" | Out-File -Append -Encoding utf8 (Join-Path $Out "pool.log")
