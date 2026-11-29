# ============================================================
# 22_run_p0_suite.ps1
# One-command runner for P0 Mandatory Experimental Closure:
#   P0-2: 91-case Multi-Organ (Blood + Pancreas + Liver) x 3 Model Families
#         x 4 Arms (passive, agentic, agentic_panel, agentic_guardrail)
#   P0-3: Causal Ablation on PBMC 3k (Arm 3 AFTER NOT_IN_DATASET_GENOME fix
#         vs Phase 1 Arm 3 BEFORE fix where TRAC returned 0.0 ABSENT)
#
# Prerequisites:
#   1) Authenticate OpenCode Go once locally:
#        cd D:\探索
#        .\pi-bio-run.ps1 auth login opencode-go --api-key
#   2) Verify models are visible:
#        .\pi-bio-run.ps1 --list-models opencode-go
#
# Uses --resume & atomic checkpoints in 11_run_pi_benchmark.py so re-running
# skips completed cases and never wastes quota.
# ============================================================
param(
    [string[]]$Models = @(
        "opencode-go/deepseek-v4.1-flash",
        "opencode-go/glm-5.3-flash",
        "opencode-go/claude-haiku-5-5"
    ),
    [string[]]$Arms = @("passive", "agentic", "agentic_panel", "agentic_guardrail"),
    [string]$Thinking = "low",
    [int]$Workers = 4,
    [switch]$SkipCausalAblation
)

$ErrorActionPreference = "Stop"
Set-Location "D:\探索"

Write-Host "=== [0/3] Checking OpenCode Go authentication via isolated Pi CLI ===" -ForegroundColor Cyan
$modelCheck = & .\pi-bio-run.ps1 --list-models opencode-go 2>&1 | Out-String
if ($modelCheck -match "No models available") {
    Write-Error "OpenCode Go is not authenticated in D:\探索\.pi-bio-agent. Run: .\pi-bio-run.ps1 auth login opencode-go --api-key"
    exit 1
}
Write-Host "OpenCode Go authenticated successfully." -ForegroundColor Green

Write-Host "`n=== [1/3] Running P0-2: 91-Case Multi-Organ x 3 Model Families x 4 Arms ===" -ForegroundColor Cyan
foreach ($m in $Models) {
    foreach ($arm in $Arms) {
        Write-Host "`n>>> Launching model=$m | arm=$arm | thinking=$Thinking | workers=$Workers" -ForegroundColor Yellow
        python D:\探索\scripts\11_run_pi_benchmark.py `
            --benchmark-dir D:\探索\benchmark_v2 `
            --mode $arm `
            --model $m `
            --thinking $Thinking `
            --workers $Workers `
            --retries 2 `
            --resume
    }
}

if (-not $SkipCausalAblation) {
    Write-Host "`n=== [2/3] Running P0-3: Causal Ablation for NOT_IN_DATASET_GENOME Fix on PBMC 3k (27 cases) ===" -ForegroundColor Cyan
    New-Item -ItemType Directory -Force -Path "D:\探索\benchmark\ablation_runs" | Out-Null
    python D:\探索\scripts\11_run_pi_benchmark.py `
        --benchmark-dir D:\探索\benchmark `
        --mode agentic_panel `
        --model "opencode-go/deepseek-v4.1-flash" `
        --thinking $Thinking `
        --workers $Workers `
        --retries 2 `
        --resume `
        --out "D:\探索\benchmark\ablation_runs\ablation_after_not_in_genome_agentic_panel_deepseek-v4.1-flash.jsonl"
}

Write-Host "`n=== [3/3] Scoring Multi-Organ Benchmark + Consensus Voting + Override Rate + Statistics ===" -ForegroundColor Cyan
python D:\探索\scripts\23_eval_consensus_and_overrides.py
& "C:\Program Files\R\R-4.5.3\bin\Rscript.exe" D:\探索\scripts\17_score_multitissue_benchmark.R
Write-Host "`nP0 SUITE COMPLETE." -ForegroundColor Green
