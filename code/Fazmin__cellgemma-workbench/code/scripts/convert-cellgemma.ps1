<#
.SYNOPSIS
  Reference conversion of google/cellgemma-e4b to a llama.cpp GGUF (Python path).
  CellGemma Workbench converts natively in Rust during its one-click install; this
  script reproduces the validated reference and is only needed to regenerate it.

.DESCRIPTION
  1. Creates a CPU-only Python venv in scripts/.venv (system Python is untouched).
  2. Shallow-clones llama.cpp at the pinned build and downloads its CUDA binaries.
  3. Downloads google/cellgemma-e4b from Hugging Face (about 15.6 GB).
  4. Converts to BF16 GGUF with convert_cellgemma.py, which re-types CellGemma's
     ~20K gene tokens as USER_DEFINED so llama.cpp tokenizes them exactly like HF.
  5. Quantizes to Q8_0 while keeping every ffn_down tensor in BF16. With plain
     Q8_0, CUDA batch-1 decoding overflows on Gemma's large FFN activations and
     the logits turn into NaN after a few dozen tokens.
  6. Starts llama-server on the result and runs scripts/phase0_checks.py
     (tokenizer parity against the HF tokenizer + a smoke generation).

  Re-running skips steps whose outputs already exist.

.EXAMPLE
  powershell -ExecutionPolicy Bypass -File scripts\convert-cellgemma.ps1
#>
param(
    [string]$Workspace = (Resolve-Path "$PSScriptRoot\..").Path,
    [string]$LlamaBuild = "b12900",
    [string]$CudaFlavor = "cuda-13.5",
    [switch]$KeepBF16
)

$ErrorActionPreference = "Stop"
$scripts = Join-Path $Workspace "scripts"
$tools = Join-Path $Workspace "tools"
$hfDir = Join-Path $Workspace "models\hf\cellgemma-e4b"
$ggufDir = Join-Path $Workspace "models\gguf"
$bf16 = Join-Path $ggufDir "cellgemma-e4b-BF16.gguf"
$q8 = Join-Path $ggufDir "cellgemma-e4b-Q8_0.gguf"
$llamaSrc = Join-Path $tools "llama.cpp"
$llamaBin = Join-Path $tools "llama-$LlamaBuild"
$py = Join-Path $scripts ".venv\Scripts\python.exe"
$env:PYTHONIOENCODING = "utf-8"

function Step($msg) { Write-Host "`n== $msg" -ForegroundColor Cyan }
New-Item -ItemType Directory -Force $tools, $ggufDir, (Join-Path $tools "downloads") | Out-Null

Step "Python venv (CPU only)"
if (-not (Test-Path $py)) { python -m venv (Join-Path $scripts ".venv") }

Step "llama.cpp source at $LlamaBuild"
if (-not (Test-Path $llamaSrc)) {
    git clone --depth 1 --branch $LlamaBuild https://github.com/ggml-org/llama.cpp.git $llamaSrc
}
& $py -m pip install -q --upgrade pip
& $py -m pip install -q -r (Join-Path $llamaSrc "requirements\requirements-convert_hf_to_gguf.txt")
& $py -m pip install -q -e (Join-Path $llamaSrc "gguf-py")
# CellGemma's tokenizer_config uses the transformers v5 format.
& $py -m pip install -q -U "transformers>=5"

Step "llama.cpp $LlamaBuild binaries ($CudaFlavor)"
if (-not (Test-Path (Join-Path $llamaBin "llama-server.exe"))) {
    $base = "https://github.com/ggml-org/llama.cpp/releases/download/$LlamaBuild"
    foreach ($zip in @("llama-$LlamaBuild-bin-win-$CudaFlavor-x64.zip", "cudart-llama-bin-win-$CudaFlavor-x64.zip")) {
        $dest = Join-Path $tools "downloads\$zip"
        if (-not (Test-Path $dest)) { curl.exe -L --fail -sS -o $dest "$base/$zip" }
        Expand-Archive -Force $dest $llamaBin
    }
}

Step "Download google/cellgemma-e4b"
& $py -c "from huggingface_hub import snapshot_download; snapshot_download('google/cellgemma-e4b', local_dir=r'$hfDir', max_workers=8)"

Step "Convert to BF16 GGUF (gene tokens as USER_DEFINED)"
if (-not (Test-Path $bf16)) {
    & $py (Join-Path $scripts "convert_cellgemma.py") $llamaSrc $hfDir $bf16 --outtype bf16
}

Step "Quantize to Q8_0 with ffn_down kept in BF16"
if (-not (Test-Path $q8)) {
    & (Join-Path $llamaBin "llama-quantize.exe") --tensor-type ffn_down=bf16 $bf16 $q8 Q8_0
}

Step "Verify: tokenizer parity and smoke generation"
$port = 8089
$server = Start-Process -FilePath (Join-Path $llamaBin "llama-server.exe") -PassThru -WindowStyle Hidden `
    -ArgumentList @("-m", "`"$q8`"", "--host", "127.0.0.1", "--port", "$port", "-c", "16384", "-np", "1", "-ngl", "999", "--no-webui")
try {
    $ok = $false
    for ($i = 0; $i -lt 180; $i++) {
        try { if ((Invoke-WebRequest -UseBasicParsing "http://127.0.0.1:$port/health").StatusCode -eq 200) { $ok = $true; break } } catch {}
        Start-Sleep -Seconds 1
    }
    if (-not $ok) { throw "llama-server did not become healthy" }
    & $py (Join-Path $scripts "phase0_checks.py") $hfDir "http://127.0.0.1:$port" --smoke
    if ($LASTEXITCODE -ne 0) { throw "Phase 0 checks failed" }
}
finally {
    Stop-Process -Id $server.Id -Force -ErrorAction SilentlyContinue
}

if (-not $KeepBF16) {
    Write-Host "Keeping BF16 GGUF for maximum-fidelity runs: $bf16 (delete it to save 15.5 GB)"
}
Step "Done. Reference files:"
Write-Host "  engine: $(Join-Path $llamaBin 'llama-server.exe')"
Write-Host "  model:  $q8"
