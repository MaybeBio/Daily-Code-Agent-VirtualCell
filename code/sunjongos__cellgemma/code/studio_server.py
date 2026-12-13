"""
CellGemma Local Perturbation Studio (Web UI + REST API)
=======================================================
Zero external web framework needed (uses Python built-in ThreadingHTTPServer).
Includes a "Release GPU/RAM Now" button so the laptop stays fast and light whenever idle.
"""
import json
import os
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from cellgemma_engine import AVAILABLE_DECODERS, CellGemmaRunner

RUNNER = CellGemmaRunner()
LOCK = threading.Lock()

HTML_UI = """<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>CellGemma Local Perturbation Studio</title>
<style>
  :root {
    --bg: #0b1120; --panel: #131c31; --border: #24324d;
    --text: #e2e8f0; --muted: #94a3b8; --accent: #10b981;
    --up: #34d399; --down: #f87171; --btn: #059669;
  }
  * { box-sizing: border-box; font-family: 'Pretendard', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; }
  body { margin: 0; background: var(--bg); color: var(--text); padding: 28px; }
  .wrap { max-width: 1120px; margin: 0 auto; }
  header { display: flex; justify-content: space-between; align-items: center; margin-bottom: 22px; border-bottom: 1px solid var(--border); padding-bottom: 16px; }
  h1 { margin: 0; font-size: 1.45rem; display: flex; align-items: center; gap: 10px; }
  .badge { font-size: 0.75rem; background: rgba(16,185,129,0.15); color: var(--accent); border: 1px solid rgba(16,185,129,0.35); padding: 3px 10px; border-radius: 999px; }
  .grid { display: grid; grid-template-columns: 360px 1fr; gap: 20px; }
  .card { background: var(--panel); border: 1px solid var(--border); border-radius: 14px; padding: 20px; }
  label { display: block; font-size: 0.82rem; color: var(--muted); margin: 12px 0 5px; }
  select, input, textarea { width: 100%; background: #090f1d; color: var(--text); border: 1px solid var(--border); border-radius: 8px; padding: 9px 11px; font-size: 0.9rem; }
  button { cursor: pointer; border: none; border-radius: 9px; padding: 11px 16px; font-weight: 600; font-size: 0.92rem; transition: opacity 0.15s; }
  button:hover { opacity: 0.9; }
  .btn-primary { width: 100%; margin-top: 16px; background: var(--btn); color: white; }
  .btn-ram { background: #334155; color: #f8fafc; font-size: 0.82rem; padding: 8px 13px; }
  .cols { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; margin-top: 14px; }
  table { width: 100%; border-collapse: collapse; font-size: 0.84rem; }
  th, td { padding: 7px 8px; border-bottom: 1px solid rgba(255,255,255,0.06); text-align: left; }
  th { color: var(--muted); font-weight: 500; }
  .up { color: var(--up); font-weight: 600; }
  .down { color: var(--down); font-weight: 600; }
  .meta { font-size: 0.83rem; color: var(--muted); display: flex; gap: 16px; flex-wrap: wrap; }
  pre { background: #090f1d; border: 1px solid var(--border); border-radius: 8px; padding: 12px; font-size: 0.78rem; max-height: 120px; overflow: auto; white-space: pre-wrap; color: #cbd5e1; }
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div>
      <h1>🧬 CellGemma Local Perturbation Studio <span class="badge">Google DeepMind E4B · Vulkan iGPU</span></h1>
      <div style="font-size:0.83rem;color:var(--muted);margin-top:4px;">단일세포 약물(SMILES)·CRISPR 유전자 넉다운·사이토카인 전사체 반응 예측 (로컬 오프라인 구동)</div>
    </div>
    <button class="btn-ram" onclick="unloadEngine()">🧹 엔진 메모리 즉시 해제 (RAM 반환)</button>
  </header>

  <div class="grid">
    <div class="card">
      <h3 style="margin-top:0;font-size:1.02rem;">섭동 실험 조건 설정</h3>
      <label>실험 유형 (Perturbation Type)</label>
      <select id="ptype" onchange="syncForm()">
        <option value="drug">💊 저분자 화합물 / 약물 (Small Molecule)</option>
        <option value="knockdown">✂️ CRISPR 유전자 억제 (Gene Knockdown)</option>
        <option value="activation">⚡ CRISPRa 유전자 활성화 (Gene Activation)</option>
        <option value="cytokine">🛡️ 사이토카인 자극 (Cytokine)</option>
      </select>

      <div id="drugFields">
        <label>약물명 (Drug Name)</label>
        <input id="drugName" value="Panobinostat" />
        <label>분자 구조 (Canonical SMILES)</label>
        <input id="smiles" value="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1" />
        <label>투여 농도 (Concentration)</label>
        <input id="conc" value="0.5 uM" />
      </div>

      <div id="geneFields" style="display:none;">
        <label>타겟 유전자 심볼 (Human Gene Symbol)</label>
        <input id="geneSym" value="MYC" placeholder="예: MYC, TP53, KRAS, IFNG" />
      </div>

      <label>Stage 2 ExpressionDecoder 데이터셋</label>
      <select id="dataset">
        <option value="tahoe">tahoe (단일세포 암세포주 약물 스크리닝)</option>
        <option value="k562">k562 (백혈병 세포주 CRISPRi)</option>
        <option value="hepg2">hepg2 (간세포암 세포주 CRISPRi)</option>
        <option value="jurkat">jurkat (T세포 백혈병 CRISPRi)</option>
        <option value="rpe1">rpe1 (정상 망막색소상피 세포 CRISPRi)</option>
        <option value="norman">norman (조합형 CRISPRa 유전자 섭동)</option>
        <option value="l1000">l1000 (LINCS L1000 약물 전사체)</option>
        <option value="sciplex">sciplex (단일세포 다중 약물 스크린)</option>
        <option value="emeraldbay">emeraldbay (저분자 약물 섭동)</option>
        <option value="parse">parse (PBMC 면역세포 사이토카인 반응)</option>
        <option value="dong">dong (면역/사이토카인 자극)</option>
        <option value="tisch">tisch (종양 미세환경 임상 단일세포)</option>
        <option value="vcc">vcc (Virtual Cell Challenge CRISPR)</option>
      </select>

      <div style="display:grid;grid-template-columns:1fr 1fr;gap:10px;">
        <div>
          <label>Control Cell 번호 (0~99)</label>
          <input id="cellIdx" type="number" value="0" min="0" max="99" />
        </div>
        <div>
          <label>최대 생성 토큰 수</label>
          <input id="maxTokens" type="number" value="2048" min="128" max="8192" />
        </div>
      </div>

      <label style="display:flex;align-items:center;gap:8px;margin-top:14px;cursor:pointer;">
        <input id="autoStop" type="checkbox" style="width:auto;" checked />
        <span>예측 완료 즉시 GPU/RAM 자동 해제 (노트북 쾌적 모드)</span>
      </label>

      <button class="btn-primary" id="runBtn" onclick="runPrediction()">🚀 세포 반응 예측 실행</button>
      <div id="statusMsg" style="margin-top:10px;font-size:0.82rem;color:var(--muted);">준비 완료</div>
    </div>

    <div class="card">
      <h3 style="margin-top:0;font-size:1.02rem;">Stage 1 + Stage 2 전사체 변화 예측 결과</h3>
      <div class="meta" id="summaryMeta">왼쪽에서 약물 또는 타겟 유전자를 선택하고 실행 버튼을 누르세요.</div>

      <div class="cols">
        <div>
          <h4 style="margin:12px 0 8px;color:var(--up);">🔼 발현 증가 상위 유전자 (+GENE)</h4>
          <table><thead><tr><th>#</th><th>유전자</th><th>Control</th><th>Predicted</th><th>LFC</th></tr></thead><tbody id="upBody"></tbody></table>
        </div>
        <div>
          <h4 style="margin:12px 0 8px;color:var(--down);">🔽 발현 감소 상위 유전자 (-GENE)</h4>
          <table><thead><tr><th>#</th><th>유전자</th><th>Control</th><th>Predicted</th><th>LFC</th></tr></thead><tbody id="downBody"></tbody></table>
        </div>
      </div>

      <h4 style="margin:16px 0 6px;font-size:0.86rem;color:var(--muted);">Stage 1 원시 잔차 유전자 시퀀스 (+GENE / -GENE)</h4>
      <pre id="rawBox">-</pre>
    </div>
  </div>
</div>

<script>
function syncForm() {
  const t = document.getElementById('ptype').value;
  document.getElementById('drugFields').style.display = (t === 'drug') ? 'block' : 'none';
  document.getElementById('geneFields').style.display = (t !== 'drug') ? 'block' : 'none';
  if (t === 'drug') document.getElementById('dataset').value = 'tahoe';
  else if (t === 'cytokine') { document.getElementById('dataset').value = 'parse'; document.getElementById('geneSym').value = 'IFNG'; }
  else { document.getElementById('dataset').value = 'k562'; document.getElementById('geneSym').value = 'MYC'; }
}

async function unloadEngine() {
  document.getElementById('statusMsg').textContent = '메모리 해제 중...';
  await fetch('/api/unload', {method: 'POST'});
  document.getElementById('statusMsg').textContent = '✅ llama-server 종료 완료 (RAM 100% 반환됨)';
}

async function runPrediction() {
  const btn = document.getElementById('runBtn');
  const msg = document.getElementById('statusMsg');
  btn.disabled = true;
  msg.textContent = '⏳ Intel Arc Vulkan 엔진 로드 및 세포 전사체 추론 중... (약 20~50초 소요)';

  const body = {
    ptype: document.getElementById('ptype').value,
    drugName: document.getElementById('drugName').value,
    smiles: document.getElementById('smiles').value,
    conc: document.getElementById('conc').value,
    geneSym: document.getElementById('geneSym').value,
    dataset: document.getElementById('dataset').value,
    cellIdx: parseInt(document.getElementById('cellIdx').value || '0', 10),
    maxTokens: parseInt(document.getElementById('maxTokens').value || '2048', 10),
    autoStop: document.getElementById('autoStop').checked
  };

  try {
    const resp = await fetch('/api/predict', {
      method: 'POST',
      headers: {'Content-Type': 'application/json'},
      body: JSON.stringify(body)
    });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.error || 'Prediction failed');

    document.getElementById('summaryMeta').innerHTML =
      `<span><b>Dataset:</b> ${data.dataset.toUpperCase()}</span>` +
      `<span><b>소요시간:</b> ${data.elapsed_sec.toFixed(1)}초 (${data.tokens_per_sec.toFixed(1)} tok/s)</span>` +
      `<span><b>검출 잔차 유전자:</b> +${data.up_count} / -${data.down_count} (총 ${data.total_genes.toLocaleString()}개 유전자 복원)</span>`;

    const fill = (id, rows, cls) => {
      document.getElementById(id).innerHTML = rows.map(r =>
        `<tr><td>${r.rank}</td><td class="${cls}">${r.gene}</td><td>${r.control.toFixed(3)}</td><td>${r.predicted.toFixed(3)}</td><td class="${cls}">${r.lfc >= 0 ? '+' : ''}${r.lfc.toFixed(3)}</td></tr>`
      ).join('');
    };
    fill('upBody', data.top.upregulated, 'up');
    fill('downBody', data.top.downregulated, 'down');
    document.getElementById('rawBox').textContent = data.raw_text || '(empty)';
    msg.textContent = body.autoStop ? '✅ 예측 완료 및 GPU/RAM 자동 반환 완료' : '✅ 예측 완료 (엔진 대기 중)';
  } catch (e) {
    msg.textContent = '❌ 오류: ' + e.message;
  } finally {
    btn.disabled = false;
  }
}
</script>
</body>
</html>
"""


class StudioHandler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        return

    def _send_json(self, status: int, obj: dict):
        raw = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def do_GET(self):
        if self.path == "/" or self.path.startswith("/index"):
            raw = HTML_UI.encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)
        elif self.path == "/api/health":
            self._send_json(200, {"ok": True, "engine_loaded": RUNNER.is_server_healthy(), "decoders": AVAILABLE_DECODERS})
        else:
            self._send_json(404, {"error": "Not found"})

    def do_POST(self):
        length = int(self.headers.get("Content-Length", "0"))
        body = json.loads(self.rfile.read(length).decode("utf-8")) if length > 0 else {}

        if self.path == "/api/unload":
            with LOCK:
                RUNNER.stop_server()
            self._send_json(200, {"unloaded": True})
            return

        if self.path == "/api/predict":
            try:
                ptype = body.get("ptype", "drug")
                if ptype == "drug":
                    pert = f"Drug name: {body.get('drugName', 'Panobinostat')}\nDrug SMILES: {body.get('smiles', '')}\nConcentration: {body.get('conc', '0.5 uM')}"
                else:
                    pert = RUNNER.format_gene_perturbation(body.get("geneSym", "MYC"), mode=ptype)

                with LOCK:
                    res = RUNNER.predict(
                        dataset=body.get("dataset", "tahoe"),
                        perturbation_text=pert,
                        cell_idx=int(body.get("cellIdx", 0)),
                        max_new_tokens=int(body.get("maxTokens", 2048)),
                        auto_stop=bool(body.get("autoStop", True)),
                    )
                self._send_json(200, {
                    "dataset": res.dataset,
                    "elapsed_sec": res.elapsed_sec,
                    "tokens_generated": res.tokens_generated,
                    "tokens_per_sec": res.tokens_per_sec,
                    "up_count": len(res.upregulated_genes),
                    "down_count": len(res.downregulated_genes),
                    "total_genes": len(res.genes),
                    "top": res.top_changes(k=15),
                    "raw_text": res.raw_text,
                })
            except Exception as e:
                self._send_json(500, {"error": str(e)})
            return

        self._send_json(404, {"error": "Not found"})


def main():
    port = int(os.environ.get("CELLGEMMA_STUDIO_PORT", "8765"))
    url = f"http://127.0.0.1:{port}"
    server = ThreadingHTTPServer(("127.0.0.1", port), StudioHandler)
    print(f"🧬 CellGemma Local Perturbation Studio running at: {url}")
    print("   Press Ctrl+C to stop.")
    if "--no-browser" not in sys.argv:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        RUNNER.stop_server()
        server.server_close()


if __name__ == "__main__":
    main()

