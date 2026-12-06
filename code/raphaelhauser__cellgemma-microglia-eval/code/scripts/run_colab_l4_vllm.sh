#!/usr/bin/env bash
set -euo pipefail

# Reproducible, WebSocket-drop-proof runner for full native bfloat16 CellGemma inference on Colab Pro.
# Auto-selects the fastest available GPU (G4 96GB -> A100 -> L4) and syncs progress every 30s via HTTPS.

SESSION="cellgemma"
export COLAB_CLI_RETRY_BACKOFF="${COLAB_CLI_RETRY_BACKOFF:-2}"

cleanup() {
  echo "[colab] Syncing any partial results before stopping '$SESSION'..."
  colab download -s "$SESSION" /content/raw_predictions.jsonl results/raw_predictions.jsonl >/dev/null 2>&1 || true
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
echo "[1/5] Provisioning Colab GPU session '$SESSION' (trying: ${CANDIDATES[*]})..."
for g in "${CANDIDATES[@]}"; do
  echo "  -> Trying GPU=$g..."
  if colab new -s "$SESSION" --gpu "$g"; then
    ALLOCATED="$g"
    break
  fi
  echo "  -> $g unavailable, trying next..."
done

if [ -z "$ALLOCATED" ]; then
  echo "[error] None of (${CANDIDATES[*]}) had capacity right now. Please retry shortly."
  exit 1
fi
echo "[1/5] Allocated GPU=$ALLOCATED."

echo "[2/5] Installing vLLM and huggingface_hub on '$SESSION'..."
echo "import subprocess, sys; subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'vllm', 'huggingface_hub']); import vllm; print('vLLM ready:', vllm.__version__)" | colab exec -s "$SESSION" --timeout 0

echo "[3/5] Uploading prompt bundle, inference script, and any partial checkpoint..."
mkdir -p results
colab upload -s "$SESSION" data/processed/inference_tasks.jsonl /content/inference_tasks.jsonl
colab upload -s "$SESSION" scripts/colab_vllm_infer.py /content/colab_vllm_infer.py
if [ -s results/raw_predictions.jsonl ]; then
  echo "[resume] Uploading existing $(wc -l < results/raw_predictions.jsonl) completed predictions..."
  colab upload -s "$SESSION" results/raw_predictions.jsonl /content/raw_predictions.jsonl
fi

echo "[4/5] Launching detached vLLM inference ($ALLOCATED) and syncing progress every 30s via HTTPS..."
cat <<'EOF' | colab exec -s "$SESSION" --timeout 30
import subprocess, time
for f in ("/content/infer.done", "/content/infer.failed", "/content/infer.log"):
    subprocess.run(["rm", "-f", f], check=False)
cmd = "python3 -u /content/colab_vllm_infer.py > /content/infer.log 2>&1 && touch /content/infer.done || touch /content/infer.failed"
p = subprocess.Popen(["bash", "-c", cmd], start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
time.sleep(2)
print("Detached launcher PID:", p.pid)
EOF

while true; do
  sleep 30
  colab download -s "$SESSION" /content/raw_predictions.jsonl results/raw_predictions.jsonl >/dev/null 2>&1 || true
  colab download -s "$SESSION" /content/infer.log /tmp/cellgemma_infer.log >/dev/null 2>&1 || true

  COUNT=0
  if [ -f results/raw_predictions.jsonl ]; then
    COUNT=$(wc -l < results/raw_predictions.jsonl | tr -d ' ')
  fi
  STATUS_LINE=$(grep -E '\[vllm\]|\[SMOKE\]|\[progress\]|\[done\]|Error:|Exception:' /tmp/cellgemma_infer.log 2>/dev/null | tail -n 1 || true)
  echo "[$(date +%H:%M:%S)] Saved locally: ${COUNT}/298 | ${STATUS_LINE:-waiting for vLLM startup...}"

  REMOTE_FILES=$(colab ls -s "$SESSION" /content 2>/dev/null || true)
  if echo "$REMOTE_FILES" | grep -q "infer.done"; then
    echo "[4/5] Remote inference signaled completion."
    break
  fi
  if echo "$REMOTE_FILES" | grep -q "infer.failed"; then
    echo "[error] Remote inference failed! Last 40 lines of /content/infer.log:"
    tail -n 40 /tmp/cellgemma_infer.log || true
    exit 1
  fi
done

echo "[5/5] Final sync of results/raw_predictions.jsonl..."
colab download -s "$SESSION" /content/raw_predictions.jsonl results/raw_predictions.jsonl
rm -f /tmp/cellgemma_infer.log
wc -l results/raw_predictions.jsonl
echo "[done] Inference complete. Session '$SESSION' will now terminate."
