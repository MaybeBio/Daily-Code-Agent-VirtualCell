# ============================================================
# pi-bio-run.ps1
# Launch your isolated bioinformatics Pi Agent from D:\探索\pi-bio
# Uses PI_CODING_AGENT_DIR = D:\探索\.pi-bio-agent (never touches E:\Pi-Agent or ~/.pi)
#
# Examples:
#   .\pi-bio-run.ps1 --list-models opencode-go
#   .\pi-bio-run.ps1 -e D:\探索\tools\bio_extension.ts --model opencode-go/qwen4-max
# ============================================================
$env:PI_CODING_AGENT_DIR = "D:\探索\.pi-bio-agent"
if (-not (Test-Path $env:PI_CODING_AGENT_DIR)) {
    New-Item -ItemType Directory -Path $env:PI_CODING_AGENT_DIR | Out-Null
}
& "D:\探索\pi-bio\pi-test.ps1" @args
