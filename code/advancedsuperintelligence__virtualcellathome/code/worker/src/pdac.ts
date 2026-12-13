/**
 * VirtualCellAtHome — Pre-Registered ADULT_PDAC 3-Drug × 3-Line Benchmark Panel (`/pdac`)
 * Keeps v1 (per-cell CP10K -> log1p) and v2 (Google Tahoe preprocessing: 20-cell sum -> scale 1,543 -> log1p)
 * side-by-side with published @TheMemeticist fast-screen scores (CC BY 4.0, DepMap 24Q4 bulk).
 *
 * Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)
 */

export function renderPdacPanelContent(): string {
  return `
    <section class="hero" style="padding-bottom:18px;">
      <div class="eyebrow">PRE-REGISTERED BENCHMARK PANEL &middot; ADULT_PDAC &middot; 0.5 &micro;M &middot; V1 &amp; V2 SIDE-BY-SIDE</div>
      <h1>PDAC 3-Drug Loop-Diuretic Benchmark Panel (v1 &amp; v2).</h1>
      <p class="lead">
        Full 8,192-token <strong>CellGemma</strong> predictions for <strong>Furosemide</strong>, <strong>Piretanide</strong>, and
        <strong>Bumetanide</strong> at <code>0.5 &micro;M</code> (plus matched <code>DMSO 0.0 &micro;M</code> model controls) across
        <strong>PANC-1 (ACH-000164)</strong>, <strong>MIA PaCa-2 (ACH-000601)</strong>, and <strong>AsPC-1 (ACH-000222)</strong> —
        showing <strong>v1</strong> (per-cell CP10K &rarr; log1p, preserved intact) and <strong>v2</strong> (Google Tahoe preprocessing:
        sum raw counts in groups of 20, scale to <code>1,543</code>, natural <code>log1p</code>, <code>seed=42</code>) side-by-side.
      </p>
      <div class="btn-row">
        <a class="btn btn-primary" href="/atlas">Open Interactive Atlas &rarr;</a>
        <a class="btn" href="/run">Queue Custom Experiment</a>
        <a class="btn" href="/api/pdac" target="_blank" rel="noopener">Download Panel JSON (GET /api/pdac) &#8599;</a>
      </div>
    </section>

    <section class="card" style="margin-bottom:20px;border-color:rgba(251,191,36,0.42);background:rgba(251,191,36,0.04);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
        <span class="badge" style="border-color:rgba(251,191,36,0.55);color:var(--amber);">PROSPECTIVE VALIDATION STATUS &middot; AWAITING INDEPENDENT MEASUREMENTS</span>
        <span id="pdac-updated-at" class="mono muted" style="font-size:0.76rem;">Loading /assets/data/pdac_panel.json...</span>
      </div>
      <p style="margin:0;color:var(--text-2);font-size:0.88rem;line-height:1.58;">
        <strong>Independent validation status:</strong> <em>Awaiting independent measurements</em> (upstream exposure duration is unspecified;
        any prospective wet-lab timepoint must be recorded before testing).
        <strong>Baseline comparison:</strong> the published fast screen (<code>@TheMemeticist</code>, CC BY 4.0) used
        <strong>Broad DepMap 24Q4 bulk RNA</strong>; both <strong>v1</strong> and <strong>v2</strong> use the exact same verified
        <strong>Tahoe-100M plate5 <code>pass_filter=full</code> DMSO_TF</strong> single-cell vehicle pool (identical barcode pool SHA-256),
        differing only in preprocessing (<code>v1</code>: per-cell CP10K &rarr; log1p; <code>v2</code>: Google Tahoe 20-cell sum &rarr; scale 1,543 &rarr; natural log1p).
      </p>
    </section>

    <div class="section-title">
      <span>1. Three-Line Drug Ranking Comparison (Fast Screen vs. Full Decoder v1 vs. Full Decoder v2)</span>
      <span class="mono muted" style="font-size:0.78rem;">Distinct scales &mdash; v1 preserved intact beside v2</span>
    </div>

    <section class="card" style="margin-bottom:22px;overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Compound (0.5 &micro;M)</th>
            <th>Published Fast-Screen Mean<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">ADULT_PDAC (DepMap bulk, CC BY 4.0)</span></th>
            <th>Blind K=1000 Seed<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">PANC-1 / MIA PaCa-2 / AsPC-1</span></th>
            <th>Full Decoder v1 Mean<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">Per-cell CP10K &rarr; log1p (preserved)</span></th>
            <th>Full Decoder v2 Mean<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">20-cell sum &rarr; 1,543 &rarr; log1p</span></th>
            <th>Tied No-Effect</th>
            <th>Independent Validation</th>
          </tr>
        </thead>
        <tbody id="pdac-summary-tbody">
          <tr><td colspan="7" class="muted mono" style="text-align:center;">Loading panel summary...</td></tr>
        </tbody>
      </table>
    </section>

    <div class="section-title">
      <span>2. Side-by-Side Per-Line Receipts: v1 (Preserved) vs. v2 (Google Tahoe Preprocessing)</span>
      <span id="pdac-completion-meta" class="mono muted" style="font-size:0.80rem;">Loading job status...</span>
    </div>

    <section class="card" style="margin-bottom:22px;overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Cell Line (DepMap)</th>
            <th>Treatment &amp; Dose</th>
            <th>v1 Score (Cov)<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">CP10K &rarr; log1p</span></th>
            <th>v1 Atlas Receipt</th>
            <th>v2 Score (Cov)<br/><span class="muted" style="font-weight:400;font-size:0.72rem;">20-cell &rarr; 1,543 &rarr; log1p</span></th>
            <th>v2 Atlas Receipt</th>
          </tr>
        </thead>
        <tbody id="pdac-runs-tbody">
          <tr><td colspan="6" class="muted mono" style="text-align:center;">Loading side-by-side runs...</td></tr>
        </tbody>
      </table>
    </section>

    <section class="grid grid-2" style="margin-bottom:22px;">
      <div class="card">
        <span class="badge badge-consensus" style="margin-bottom:8px;">FROZEN SCORING RULE (PRE-REGISTERED)</span>
        <h3 style="margin:0 0 8px;font-size:1.02rem;">ADULT_PDAC 29-Gene Control-Subtracted Score</h3>
        <p style="margin:0 0 10px;color:var(--text-2);font-size:0.84rem;line-height:1.55;">
          Applied identically to both <strong>v1</strong> and <strong>v2</strong> using the exact 29-gene <code>ADULT_PDAC</code>
          signature from <code>fast_screen_provenance.json</code> and last-write-wins decoded <code>predicted_lfc</code>:
        </p>
        <pre style="margin:0 0 10px;padding:8px 10px;font-size:0.76rem;background:var(--surface-2);border:1px solid var(--border);border-radius:8px;overflow-x:auto;"><code>delta(g) = LFC_drug(g) - LFC_DMSO_control(g)
score = mean(delta_up) - mean(delta_dn)
      - 0.35 * max(0, mean(delta_stress))
      - 0.35 * max(0, mean(delta_escape))</code></pre>
        <p class="muted" style="margin:0;font-size:0.80rem;">
          The scoring rule substitutes zero for a missing gene separately in the drug and vehicle runs, then subtracts the vehicle value. The displayed <code>reported / 29</code> counts genes in the drug run. A score can therefore be nonzero even when the drug run reports 0/29.
          A difference of 0.05 or less is a tie under the panel’s descriptive rule. This cutoff does not estimate biological variability or statistical equivalence.
        </p>
      </div>

      <div class="card">
        <span class="badge" style="margin-bottom:8px;border-color:rgba(56,189,248,0.5);color:var(--cyan);">VERIFIED PER-LINE BASELINE PROVENANCE (V1 &amp; V2)</span>
        <h3 style="margin:0 0 8px;font-size:1.02rem;">Pinned Tahoe-100M Plate5 Controls + CC BY 4.0 Source</h3>
        <div id="pdac-baselines-list" class="mono" style="font-size:0.74rem;color:var(--text-2);display:grid;gap:6px;margin-bottom:10px;">
          Loading baseline provenance...
        </div>
        <p class="muted" style="margin:0;font-size:0.79rem;line-height:1.48;">
          Published fast-screen scores &amp; ADULT_PDAC signature: <strong>@TheMemeticist</strong>,
          <a href="https://github.com/TheMemeticist/cellgemma-open-repurposing/tree/123ef84d2f61d9c6745c63e0a42d991414bb0a34" target="_blank" rel="noopener">CellGemma Open Repurposing</a>
          (commit <code>123ef84d</code>, <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener">CC BY 4.0</a>).
          Cell identities verified against Broad DepMap 24Q4 <code>Model.csv</code> (<code>ACH-000601 = MIA PaCa-2</code>).
        </p>
      </div>
    </section>

    <script>
      (function () {
        function el(id) { return document.getElementById(id); }
        function esc(s) {
          return String(s == null ? "" : s)
            .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
        }
        function fmtNum(v, digits) {
          if (v == null || !Number.isFinite(Number(v))) return "—";
          const n = Number(v);
          return (n > 0 ? "+" : "") + n.toFixed(digits == null ? 4 : digits);
        }

        fetch("/assets/data/pdac_panel.json")
          .then(function (r) { if (!r.ok) throw new Error("HTTP " + r.status); return r.json(); })
          .then(function (data) {
            const v2 = data.v2 || null;
            el("pdac-updated-at").textContent =
              "v1 GPU: " + (data.gpu_elapsed_sec != null ? (data.gpu_elapsed_sec + "s") : "—") +
              " · v2 GPU: " + (v2 && v2.gpu_elapsed_sec != null ? (v2.gpu_elapsed_sec + "s") : "pending");

            const v2ByComp = {};
            if (v2 && Array.isArray(v2.drug_summary)) {
              v2.drug_summary.forEach(function (d) { v2ByComp[d.compound] = d; });
            }

            const summary = Array.isArray(data.drug_summary) ? data.drug_summary : [];
            el("pdac-summary-tbody").innerHTML = summary.map(function (d) {
              const d2 = v2ByComp[d.compound] || null;
              const blindStr = d.blind_k1000_by_line
                ? Object.entries(d.blind_k1000_by_line).map(function (kv) { return kv[0] + ": " + (kv[1] != null ? kv[1] : "unreported"); }).join(" · ")
                : "Unreported in source";
              return '<tr>' +
                '<td><strong>' + esc(d.compound) + '</strong><div class="mono muted" style="font-size:0.74rem;">CID ' + esc(d.pubchem_cid) + ' · ' + esc(d.dose_uM) + ' &micro;M</div></td>' +
                '<td class="mono"><strong>' + fmtNum(d.published_stage1_mean, 3) + '</strong><div class="muted" style="font-size:0.72rem;">Rank #' + esc(d.published_rank) + '</div></td>' +
                '<td class="mono" style="font-size:0.75rem;">' + esc(blindStr) + '</td>' +
                '<td class="mono"><strong>' + fmtNum(d.full_decoder_three_line_mean, 4) + '</strong><div class="muted" style="font-size:0.71rem;">' + esc(d.full_decoder_rank_label || "") + '</div></td>' +
                '<td class="mono">' + (d2 && d2.full_decoder_three_line_mean != null
                  ? '<strong style="color:var(--emerald);">' + fmtNum(d2.full_decoder_three_line_mean, 4) + '</strong><div class="muted" style="font-size:0.71rem;">' + esc(d2.full_decoder_rank_label || "") + '</div>'
                  : '<span class="muted">Pending v2</span>') + '</td>' +
                '<td class="mono muted">0.000</td>' +
                '<td><span class="badge" style="border-color:rgba(251,191,36,0.5);color:var(--amber);">Awaiting independent measurements</span></td>' +
              '</tr>';
            }).join("");

            const v1Runs = Array.isArray(data.runs) ? data.runs : [];
            const v2Runs = (v2 && Array.isArray(v2.runs)) ? v2.runs : [];
            const v2Map = {};
            v2Runs.forEach(function (r) { v2Map[r.cell_context + "|" + r.compound] = r; });

            const v1Done = v1Runs.filter(function (r) { return r.status === "published"; }).length;
            const v2Done = v2Runs.filter(function (r) { return r.status === "published"; }).length;
            el("pdac-completion-meta").textContent =
              "v1: " + v1Done + "/" + v1Runs.length + " published · v2: " + v2Done + "/" + (v2Runs.length || 12) + " published";

            el("pdac-runs-tbody").innerHTML = v1Runs.map(function (r1) {
              const r2 = v2Map[r1.cell_context + "|" + r1.compound] || null;
              const v1ScoreHtml = r1.is_control
                ? '<span class="muted">0.0000 (anchor)</span>'
                : '<strong>' + fmtNum(r1.control_subtracted_pdac_score, 4) + '</strong> <span class="muted">(' + esc(r1.signature_reported_genes) + '/29)</span>';
              const v2ScoreHtml = !r2
                ? '<span class="muted">Pending v2</span>'
                : (r2.is_control
                    ? '<span class="muted">0.0000 (anchor)</span>'
                    : '<strong style="color:var(--emerald);">' + fmtNum(r2.control_subtracted_pdac_score, 4) + '</strong> <span class="muted">(' + esc(r2.signature_reported_genes) + '/29)</span>');
              const v1Link = r1.task_id
                ? '<a class="btn btn-sm" href="/atlas?task=' + encodeURIComponent(r1.task_id) + '">v1 Atlas &rarr;</a><div class="mono muted" style="font-size:0.68rem;margin-top:2px;">' + esc(String(r1.baseline_sha256 || "").slice(0, 10)) + '</div>'
                : '—';
              const v2Link = r2 && r2.status === "published" && r2.task_id
                ? '<a class="btn btn-sm btn-primary" href="/atlas?task=' + encodeURIComponent(r2.task_id) + '">v2 Atlas &rarr;</a><div class="mono muted" style="font-size:0.68rem;margin-top:2px;">' + esc(String(r2.baseline_sha256 || "").slice(0, 10)) + '</div>'
                : '<span class="muted mono" style="font-size:0.74rem;">' + esc((r2 && r2.status) || "pending") + '</span>';
              return '<tr>' +
                '<td><strong>' + esc(r1.cell_context) + '</strong><div class="mono muted" style="font-size:0.73rem;">' + esc(r1.depmap_id) + '</div></td>' +
                '<td><strong>' + esc(r1.compound) + '</strong> <span class="mono muted">(' + esc(r1.dose) + ')</span>' +
                  (r1.is_control ? ' <span class="badge" style="font-size:0.66rem;">Control</span>' : '') +
                '</td>' +
                '<td class="mono">' + v1ScoreHtml + '</td>' +
                '<td>' + v1Link + '</td>' +
                '<td class="mono">' + v2ScoreHtml + '</td>' +
                '<td>' + v2Link + '</td>' +
              '</tr>';
            }).join("");

            const b1 = Array.isArray(data.baselines) ? data.baselines : [];
            const b2 = (v2 && Array.isArray(v2.baselines)) ? v2.baselines : [];
            const linesHtml = []
              .concat(b1.map(function (b) {
                return '<div><strong>[v1] ' + esc(b.cell_context) + '</strong>: <a href="' + esc(b.asset || b.baseline_asset) + '" target="_blank" rel="noopener">' + esc(b.baseline_id) + '</a> (<code>' + esc(String(b.baseline_sha256 || "").slice(0, 12)) + '</code>, ' + esc(b.n_cells_used) + ' cells CP10K)</div>';
              }))
              .concat(b2.map(function (b) {
                return '<div><strong style="color:var(--emerald);">[v2] ' + esc(b.cell_context) + '</strong>: <a href="' + esc(b.asset || b.baseline_asset) + '" target="_blank" rel="noopener">' + esc(b.baseline_id) + '</a> (<code>' + esc(String(b.baseline_sha256 || "").slice(0, 12)) + '</code>, ' + esc(b.n_groups) + '&times;20=' + esc(b.n_cells_used) + ' cells, scale 1543, seed=42)</div>';
              }));
            el("pdac-baselines-list").innerHTML = linesHtml.join("");
          })
          .catch(function (err) {
            el("pdac-updated-at").textContent = "Failed to load pdac_panel.json: " + String(err);
          });
      })();
    </script>
  `;
}
