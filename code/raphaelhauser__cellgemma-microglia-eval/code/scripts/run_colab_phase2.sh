#!/usr/bin/env bash
set -euo pipefail

# Phase 2 runner: 72 prompts (greedy T=0, n=5 consensus, wet-lab human microglia benchmarks).
# Syncs results/phase2_predictions.jsonl every 30s over HTTPS with zero WebSocket keepalive hangs.

SESSION="cellgemma"
export COLAB_CLI_RETRY_BACKOFF="${COLAB_CLI_RETRY_BACKOFF:-2}"

cleanup() {
  echo "[colab] Syncing partial Phase 2 results before stopping '$SESSION'..."
  colab download -s "$SESSION" /content/phase2_predictions.jsonl results/phase2_predictions.jsonl >/dev/null 2>&1 || true
  echo "[colab] Stopping session '$SESSION'..."
  colab stop -s "$SESSION" >/dev/null 2>&1 || true
}
trap cleanup EXIT

if [ -n "${GPU:-}" ]; then
  CANDIDATES=("$GPU")
else
  CANDIDATES=("G4" "A100" "L4")
fi

ALLOCATED=""
MAX_ROUNDS="${MAX_ROUNDS:-10}"
echo "[1/5] Provisioning Colab GPU session '$SESSION' (trying: ${CANDIDATES[*]}, up to $MAX_ROUNDS rounds)..."
for round in $(seq 1 "$MAX_ROUNDS"); do
  for g in "${CANDIDATES[@]}"; do
    echo "  -> [round $round/$MAX_ROUNDS] Trying GPU=$g..."
    if colab new -s "$SESSION" --gpu "$g"; then
      ALLOCATED="$g"
      break 2
    fi
    echo "  -> $g unavailable, trying next..."
  done
  if [ "$round" -lt "$MAX_ROUNDS" ]; then
    echo "  -> All GPUs busy on round $round/$MAX_ROUNDS; waiting 20s before retry..."
    sleep 20
  fi
done

if [ -z "$ALLOCATED" ]; then
  echo "[error] None of (${CANDIDATES[*]}) had capacity after $MAX_ROUNDS rounds."
  exit 1
fi
echo "[1/5] Allocated GPU=$ALLOCATED."

echo "[2/5] Installing vLLM and huggingface_hub on '$SESSION'..."
echo "import subprocess, sys; subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'vllm', 'huggingface_hub']); import vllm; print('vLLM ready:', vllm.__version__)" | colab exec -s "$SESSION" --timeout 0

echo "[3/5] Uploading 72 Phase 2 prompts and inference script..."
mkdir -p results
colab upload -s "$SESSION" data/processed/phase2_tasks.jsonl /content/phase2_tasks.jsonl
colab upload -s "$SESSION" scripts/colab_vllm_infer.py /content/colab_vllm_infer.py
if [ -s results/phase2_predictions.jsonl ]; then
  echo "[resume] Uploading existing $(wc -l < results/phase2_predictions.jsonl) Phase 2 predictions..."
  colab upload -s "$SESSION" results/phase2_predictions.jsonl /content/phase2_predictions.jsonl
fi

echo "[4/5] Launching detached Phase 2 vLLM run ($ALLOCATED) and syncing every 30s via HTTPS..."
cat <<'EOF' | colab exec -s "$SESSION" --timeout 30
import subprocess, time
for f in ("/content/infer.done", "/content/infer.failed", "/content/infer.log"):
    subprocess.run(["rm", "-f", f], check=False)
cmd = (
    "CELLGEMMA_TASKS_PATH=/content/phase2_tasks.jsonl "
    "CELLGEMMA_OUTPUT_PATH=/content/phase2_predictions.jsonl "
    "python3 -u /content/colab_vllm_infer.py > /content/infer.log 2>&1 "
    "&& touch /content/infer.done || touch /content/infer.failed"
)
p = subprocess.Popen(["bash", "-c", cmd], start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
time.sleep(2)
print("Detached Phase 2 PID:", p.pid)
EOF

while true; do
  sleep 30
  colab download -s "$SESSION" /content/phase2_predictions.jsonl results/phase2_predictions.jsonl >/dev/null 2>&1 || true
  colab download -s "$SESSION" /content/infer.log /tmp/cellgemma_p2.log >/dev/null 2>&1 || true

  COUNT=0
  if [ -f results/phase2_predictions.jsonl ]; then
    COUNT=$(wc -l < results/phase2_predictions.jsonl | tr -d ' ')
  fi
  STATUS_LINE=$(grep -E '\[vllm\]|\[progress\]|\[done\]|Error:|Exception:' /tmp/cellgemma_p2.log 2>/dev/null | tail -n 1 || true)
  echo "[$(date +%H:%M:%S)] Saved locally: ${COUNT}/72 | ${STATUS_LINE:-waiting for vLLM startup...}"

  REMOTE_FILES=$(colab ls -s "$SESSION" /content 2>/dev/null || true)
  if echo "$REMOTE_FILES" | grep -q "infer.done"; then
    echo "[4/5] Remote Phase 2 inference signaled completion."
    break
  fi
  if echo "$REMOTE_FILES" | grep -q "infer.failed"; then
    echo "[error] Remote inference failed! Last 40 lines of /content/infer.log:"
    tail -n 40 /tmp/cellgemma_p2.log || true
    exit 1
  fi
done

echo "[5/5] Final sync of results/phase2_predictions.jsonl..."
colab download -s "$SESSION" /content/phase2_predictions.jsonl results/phase2_predictions.jsonl
rm -f /tmp/cellgemma_p2.log
wc -l results/phase2_predictions.jsonl
echo "[done] Phase 2 complete. Session '$SESSION' will now terminate."
