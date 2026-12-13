<#
.SYNOPSIS
  VirtualCellAtHome -- 1-Paste Windows Bootstrap & GPU Worker Launcher
.DESCRIPTION
  Safe to paste into Windows Command Prompt (cmd.exe) or PowerShell from ANY directory
  (including C:\Windows\System32). Automatically clones or updates VirtualCellAtHome into
  %USERPROFILE%\virtualcellathome (unless already inside a local checkout), detects your
  GPU/CPU hardware, prepares an isolated Python 3.10-3.13 .venv with CUDA PyTorch, and
  launches your chosen Speedrun or Full 8K verification batch.

  Inspect source anytime:
    https://virtualcellathome.advancedsuperintelligence.workers.dev/install.ps1
    https://github.com/advancedsuperintelligence/virtualcellathome
  License: 0BSD (code) | Maintained by @advancedsuperintelligence
#>
[CmdletBinding()]
param(
  [string]$Handle = "",
  [ValidateSet("logit-screen", "full")]
  [string]$Mode = "logit-screen",
  [ValidateSet("10m", "1h", "overnight")]
  [string]$Duration = "10m",
  [int]$BatchSize = 4,
  [string]$ApiUrl = "https://virtualcellathome.advancedsuperintelligence.workers.dev",
  [string]$InstallDir = "",
  [string]$TaskId = "",
  [string]$BlockId = "",
  [string]$Drug = "",
  [string]$Cell = "A549",
  [string]$Dose = "0.5",
  [switch]$CheckOnly
)

$ErrorActionPreference = "Stop"
try { [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12 } catch {}

$RepoUrl = "https://github.com/advancedsuperintelligence/virtualcellathome.git"
$ZipUrl  = "https://github.com/advancedsuperintelligence/virtualcellathome/archive/refs/heads/main.zip"

function Write-Step([string]$Msg) { Write-Host "`n==> $Msg" -ForegroundColor Cyan }
function Write-Ok([string]$Msg)   { Write-Host "    [OK] $Msg" -ForegroundColor Green }
function Write-Warn([string]$Msg) { Write-Host "    [!]  $Msg" -ForegroundColor Yellow }
function Write-Fail([string]$Msg) { Write-Host "    [X]  $Msg" -ForegroundColor Red }

Write-Host "========================================================================" -ForegroundColor Cyan
Write-Host "  VirtualCellAtHome -- 1-Paste Windows GPU Launcher (@advancedsuperintelligence)" -ForegroundColor Cyan
Write-Host "========================================================================" -ForegroundColor Cyan

# ---------------------------------------------------------------------------
# 1. Resolve safe working folder (NEVER write inside C:\Windows\System32)
# ---------------------------------------------------------------------------
Write-Step "[1/4] Checking VirtualCellAtHome workspace..."

if ($InstallDir) {
  $RepoDir = $InstallDir
} elseif (Test-Path (Join-Path (Get-Location).Path "client\virtualcell_worker.py")) {
  $RepoDir = (Get-Location).Path
} else {
  $RepoDir = Join-Path $env:USERPROFILE "virtualcellathome"
}

$WorkerScript = Join-Path $RepoDir "client\virtualcell_worker.py"
if (-not (Test-Path $WorkerScript)) {
  if ($CheckOnly) {
    Write-Warn "Repo not present yet at $RepoDir (would clone or download ZIP in normal mode)."
  } else {
    $gitCmd = Get-Command git -ErrorAction SilentlyContinue
    if ($gitCmd) {
      Write-Host "    Cloning $RepoUrl -> $RepoDir ..."
      & $gitCmd.Source clone --depth 1 $RepoUrl $RepoDir
      if ($LASTEXITCODE -ne 0) { throw "git clone failed with exit code $LASTEXITCODE" }
    } else {
      Write-Warn "Git not found -- downloading source archive directly via HTTPS..."
      $tmpZip = Join-Path $env:TEMP "virtualcellathome-main.zip"
      $tmpExt = Join-Path $env:TEMP ("vcah-extract-" + [Guid]::NewGuid().ToString("N").Substring(0, 8))
      Invoke-WebRequest -Uri $ZipUrl -OutFile $tmpZip -UseBasicParsing
      Expand-Archive -Path $tmpZip -DestinationPath $tmpExt -Force
      $unpacked = Join-Path $tmpExt "virtualcellathome-main"
      if (-not (Test-Path $unpacked)) { throw "Unexpected archive layout in $tmpZip" }
      New-Item -ItemType Directory -Path $RepoDir -Force | Out-Null
      Copy-Item -Path (Join-Path $unpacked "*") -Destination $RepoDir -Recurse -Force
      Remove-Item -Path $tmpZip, $tmpExt -Recurse -Force -ErrorAction SilentlyContinue
    }
    Write-Ok "Downloaded VirtualCellAtHome to $RepoDir"
  }
} else {
  Write-Ok "Found workspace: $RepoDir"
}

if (Test-Path $RepoDir) {
  Set-Location $RepoDir
}

# ---------------------------------------------------------------------------
# 2. Helper: find Python candidates & test PyTorch CUDA readiness
# ---------------------------------------------------------------------------
function Get-PythonVersionTuple([string]$Exe, [string[]]$PrefixArgs) {
  try {
    $allArgs = @()
    if ($PrefixArgs) { $allArgs += $PrefixArgs }
    $allArgs += @("-c", "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}|{sys.executable}')")
    $out = & $Exe @allArgs 2>$null
    if ($LASTEXITCODE -eq 0 -and $out) {
      $line = ($out | Select-Object -First 1).ToString().Trim()
      $parts = $line -split "\|", 2
      if ($parts.Length -eq 2 -and $parts[0] -match '^(\d+)\.(\d+)\.(\d+)$') {
        return [PSCustomObject]@{
          Major = [int]$Matches[1]
          Minor = [int]$Matches[2]
          Micro = [int]$Matches[3]
          Version = $parts[0]
          Executable = $parts[1]
        }
      }
    }
  } catch {}
  return $null
}

function Test-CudaReadyPython([string]$PyExe) {
  if (-not $PyExe -or -not (Test-Path $PyExe)) { return $false }
  try {
    $code = "import torch, transformers; v=tuple(int(x) for x in transformers.__version__.split('.')[:2] if x.isdigit()); assert torch.cuda.is_available() and v >= (5, 0); print('OK')"
    $out = & $PyExe -c $code 2>$null
    return ($LASTEXITCODE -eq 0 -and ($out -join "") -match "OK")
  } catch {
    return $false
  }
}

$VenvPy = Join-Path $RepoDir ".venv\Scripts\python.exe"
$UvCmd  = Get-Command uv -ErrorAction SilentlyContinue

# Collect installed Python runtimes (preferring .venv, then active env, then 3.12/3.11/3.13/3.10)
$ProbeSpecs = @()
if (Test-Path $VenvPy) { $ProbeSpecs += @{ Exe = $VenvPy; Args = @() } }
if ($env:VIRTUAL_ENV) {
  $vePy = Join-Path $env:VIRTUAL_ENV "Scripts\python.exe"
  if (Test-Path $vePy) { $ProbeSpecs += @{ Exe = $vePy; Args = @() } }
}
if ($env:CONDA_PREFIX) {
  $coPy = Join-Path $env:CONDA_PREFIX "python.exe"
  if (Test-Path $coPy) { $ProbeSpecs += @{ Exe = $coPy; Args = @() } }
}
$pyLauncher = Get-Command py -ErrorAction SilentlyContinue
if ($pyLauncher) {
  foreach ($ver in @("-3.12", "-3.11", "-3.13", "-3.10")) {
    $ProbeSpecs += @{ Exe = $pyLauncher.Source; Args = @($ver) }
  }
}
foreach ($name in @("python", "python3")) {
  $cmd = Get-Command $name -ErrorAction SilentlyContinue
  if ($cmd) { $ProbeSpecs += @{ Exe = $cmd.Source; Args = @() } }
}

$SeenExes = @{}
$AllPythons = @()
$CompatPythons = @()
foreach ($spec in $ProbeSpecs) {
  $info = Get-PythonVersionTuple $spec.Exe $spec.Args
  if ($info -and -not $SeenExes.ContainsKey($info.Executable.ToLowerInvariant())) {
    $SeenExes[$info.Executable.ToLowerInvariant()] = $true
    $AllPythons += $info
    if ($info.Major -eq 3 -and $info.Minor -ge 10 -and $info.Minor -le 13) {
      $CompatPythons += $info
    }
  }
}

# ---------------------------------------------------------------------------
# 3. Detect GPU / hardware tier BEFORE downloading any large ML packages
# ---------------------------------------------------------------------------
Write-Step "[2/4] Detecting local GPU & hardware tier..."

$Tier = "unknown"
$GpuName = ""
$VramGib = 0.0
$DetectScript = Join-Path $RepoDir "client\detect_hardware.py"
$ProbePy = if ($AllPythons.Count -gt 0) { $AllPythons[0].Executable } else { $null }

if ($ProbePy -and (Test-Path $DetectScript)) {
  try {
    $hwRaw = & $ProbePy $DetectScript --json --no-torch-fallback 2>$null
    if ($LASTEXITCODE -eq 0 -and $hwRaw) {
      $hw = ($hwRaw -join "`n") | ConvertFrom-Json
      $Tier = [string]$hw.tier
      if ($hw.hardware.primary_cuda_gpu) {
        $GpuName = [string]$hw.hardware.primary_cuda_gpu.name
        $VramGib = [double]$hw.hardware.primary_cuda_gpu.vram_gib
      }
      Write-Ok ("Detected tier: {0} ({1})" -f $hw.tier_label, $hw.verification_status)
      if ($GpuName) { Write-Ok ("Primary GPU: {0} ({1:N1} GiB VRAM)" -f $GpuName, $VramGib) }
    }
  } catch {
    Write-Warn "Hardware probe warning: $($_.Exception.Message)"
  }
} else {
  $nv = Get-Command nvidia-smi -ErrorAction SilentlyContinue
  if ($nv) {
    $nvLine = (& $nv.Source --query-gpu=name,memory.total --format=csv,noheader,nounits 2>$null | Select-Object -First 1)
    if ($nvLine -and $nvLine -match '^([^,]+),\s*(\d+)') {
      $GpuName = $Matches[1].Trim()
      $VramGib = [math]::Round(([double]$Matches[2]) / 1024.0, 2)
      if ($VramGib -ge 23.5) { $Tier = "cuda_24gb_plus" }
      elseif ($VramGib -ge 15.5) { $Tier = "cuda_16gb_to_23gb" }
      else { $Tier = "cpu_16gb_plus" }
      Write-Ok ("Primary GPU: {0} ({1:N1} GiB VRAM) -> {2}" -f $GpuName, $VramGib, $Tier)
    }
  }
}

if ($Tier -eq "cuda_16gb_to_23gb" -and $BatchSize -gt 2) {
  Write-Warn "Detected 16-23 GB GPU -- automatically adjusting batch size from $BatchSize to 2 for VRAM safety."
  $BatchSize = 2
}

if ($Tier -ne "cuda_24gb_plus" -and $Tier -ne "cuda_16gb_to_23gb" -and $Tier -ne "unknown") {
  Write-Warn "This machine does not have an NVIDIA CUDA GPU with >= 16 GB VRAM (detected tier: $Tier)."
  Write-Host "    You still have two ways to contribute right away:" -ForegroundColor White
  Write-Host "      1) No-GPU Google Space (instant in browser): $ApiUrl/studio" -ForegroundColor Gray
  Write-Host "      2) CPU Community Beta canary (16+ GB RAM):  python client/speedrun_portable.py --backend llamacpp --canary-only" -ForegroundColor Gray
  Write-Host "      3) Full setup guide:                        $ApiUrl/contribute" -ForegroundColor Gray
  exit 0
}

# ---------------------------------------------------------------------------
# 4. Prepare Python 3.10-3.13 environment with CUDA PyTorch + requirements
# ---------------------------------------------------------------------------
Write-Step "[3/4] Checking Python 3.10-3.13 & CUDA PyTorch environment..."

$RunPy = $null
foreach ($p in $CompatPythons) {
  if (Test-CudaReadyPython $p.Executable) {
    $RunPy = $p.Executable
    Write-Ok ("Reusing ready CUDA PyTorch environment: {0} (Python {1})" -f $RunPy, $p.Version)
    break
  }
}

if (-not $RunPy) {
  if ($CheckOnly) {
    if ($UvCmd) {
      Write-Ok ("uv detected ({0}) -- would create Python 3.12 .venv at {1} and install CUDA PyTorch + requirements." -f $UvCmd.Source, $VenvPy)
    } elseif ($CompatPythons.Count -gt 0) {
      Write-Ok ("Compatible Python {0} found ({1}) -- would create .venv at {2} and install CUDA PyTorch + requirements." -f $CompatPythons[0].Version, $CompatPythons[0].Executable, $VenvPy)
    } else {
      $foundStr = if ($AllPythons.Count -gt 0) { ($AllPythons | ForEach-Object { $_.Version }) -join ", " } else { "none" }
      Write-Warn ("No Python 3.10-3.13 or uv found (detected Python: {0}). Install uv or Python 3.12 first:" -f $foundStr)
      Write-Host "    winget install --id Astral-sh.uv" -ForegroundColor Yellow
      Write-Host "    # OR: winget install --id Python.Python.3.12" -ForegroundColor Yellow
    }
    $RunPy = $VenvPy
  } else {
    if (-not (Test-Path $VenvPy)) {
      if ($UvCmd) {
        Write-Host "    Creating isolated Python 3.12 virtual environment via uv..."
        & $UvCmd.Source venv --python 3.12 (Join-Path $RepoDir ".venv")
        if ($LASTEXITCODE -ne 0) { throw "uv venv failed with exit code $LASTEXITCODE" }
      } elseif ($CompatPythons.Count -gt 0) {
        $basePy = $CompatPythons[0]
        Write-Host ("    Creating isolated virtual environment with Python {0} ({1})..." -f $basePy.Version, $basePy.Executable)
        & $basePy.Executable -m venv (Join-Path $RepoDir ".venv")
        if ($LASTEXITCODE -ne 0) { throw "python -m venv failed with exit code $LASTEXITCODE" }
      } else {
        $foundStr = if ($AllPythons.Count -gt 0) { ($AllPythons | ForEach-Object { $_.Version }) -join ", " } else { "none" }
        Write-Fail ("PyTorch CUDA requires Python 3.10-3.13 (found only: {0})." -f $foundStr)
        Write-Host "    Fix in 10 seconds (run one of these, then re-paste this launcher):" -ForegroundColor Yellow
        Write-Host "      winget install --id Astral-sh.uv" -ForegroundColor White
        Write-Host "      winget install --id Python.Python.3.12" -ForegroundColor White
        exit 1
      }
    }

    $RunPy = $VenvPy
    if (-not (Test-CudaReadyPython $RunPy)) {
      $TorchWheel = if ($GpuName -match "RTX\s*50|Blackwell|B100|B200") {
        "https://download.pytorch.org/whl/cu128"
      } else {
        "https://download.pytorch.org/whl/cu126"
      }
      Write-Host "    Installing CUDA PyTorch ($TorchWheel) + VirtualCellAtHome dependencies (one-time setup)..."
      $ReqFile = Join-Path $RepoDir "client\requirements.txt"
      if ($UvCmd) {
        & $UvCmd.Source pip install --python $RunPy torch --index-url $TorchWheel
        if ($LASTEXITCODE -ne 0) { throw "CUDA PyTorch install via uv failed ($LASTEXITCODE)" }
        & $UvCmd.Source pip install --python $RunPy -r $ReqFile
        if ($LASTEXITCODE -ne 0) { throw "requirements install via uv failed ($LASTEXITCODE)" }
      } else {
        & $RunPy -m pip install --upgrade pip
        & $RunPy -m pip install torch --index-url $TorchWheel
        if ($LASTEXITCODE -ne 0) { throw "CUDA PyTorch install failed ($LASTEXITCODE)" }
        & $RunPy -m pip install -r $ReqFile
        if ($LASTEXITCODE -ne 0) { throw "requirements install failed ($LASTEXITCODE)" }
      }
      Write-Ok "CUDA PyTorch & dependencies ready in $RunPy"
    }
  }
}

# ---------------------------------------------------------------------------
# 5. Resolve public volunteer handle & launch worker
# ---------------------------------------------------------------------------
Write-Step "[4/4] Launching VirtualCellAtHome worker..."

$CleanHandle = ($Handle -replace '[^a-zA-Z0-9._-]', '').Trim()
if (-not $CleanHandle -or $CleanHandle -eq "your-handle") {
  if ($CheckOnly) {
    $CleanHandle = "anonymous"
  } else {
    try {
      $entered = Read-Host "    Public volunteer handle for leaderboard credit (press Enter for anonymous)"
      $CleanHandle = ($entered -replace '[^a-zA-Z0-9._-]', '').Trim()
    } catch {}
    if (-not $CleanHandle) { $CleanHandle = "anonymous" }
  }
}

$WorkerArgs = @(
  (Join-Path $RepoDir "client\virtualcell_worker.py"),
  "--api-url", $ApiUrl,
  "--handle", $CleanHandle,
  "--mode", $Mode,
  "--batch-size", $BatchSize.ToString()
)
if ($Mode -eq "logit-screen") {
  $WorkerArgs += @("--duration", $Duration)
}
if ($TaskId)  { $WorkerArgs += @("--task-id", $TaskId) }
if ($BlockId) { $WorkerArgs += @("--block-id", $BlockId) }
if ($Drug)    { $WorkerArgs += @("--drug", $Drug, "--cell", $Cell, "--dose-um", $Dose) }

Write-Host ("    Command: {0} {1}" -f $RunPy, ($WorkerArgs -join " ")) -ForegroundColor Gray
if ($CheckOnly) {
  Write-Ok "CheckOnly mode complete -- no files modified and no GPU worker launched."
  exit 0
}

Write-Host "    First run downloads google/cellgemma-e4b (~18 GB) from Hugging Face." -ForegroundColor Gray
Write-Host "    Press Ctrl+C once anytime to finish and upload the current batch cleanly." -ForegroundColor Gray
& $RunPy @WorkerArgs
exit $LASTEXITCODE
