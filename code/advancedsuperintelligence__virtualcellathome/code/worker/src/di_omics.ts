/**
 * VirtualCellAtHome — Worked Benchmark: di-omics K562 20-Knockdown CPU Rescore (pinned dd51858)
 * Credits: di-omics/cellgemma-k562 (MIT) & Google DeepMind CellGemma (Apache-2.0 NOTICE preserved)
 * License: 0BSD (@advancedsuperintelligence)
 */

export function renderDiOmicsBenchmarkContent(): string {
  return `
    <section class="hero">
      <div class="eyebrow">WORKED BENCHMARK &middot; CPU RESCORING OF PUBLISHED OUTPUTS &middot; PINNED COMMIT dd51858</div>
      <h1>di-omics K562 20-Knockdown Benchmark</h1>
      <p class="lead">
        Independent CPU rescoring of 20 published K562 CRISPRi knockdown predictions from
        <a href="https://github.com/di-omics/cellgemma-k562/tree/dd51858" target="_blank" rel="noopener noreferrer" style="color:var(--cyan);">di-omics/cellgemma-k562 @ dd51858</a>
        against upstream wet-lab measurements (<strong>Replogle et al. 2022 K562 Perturb-seq / Virtual Cell Challenge</strong>).
        No GPU compute was run for this rescore; all numbers match the bundled <code class="mono">rescored_per_gene.csv</code> byte-for-byte.
      </p>
      <div class="btn-row">
        <a class="btn btn-primary" href="/api/di-omics" target="_blank" rel="noopener">Raw Benchmark JSON &#8599;</a>
        <a class="btn" href="https://github.com/di-omics/cellgemma-k562/tree/dd51858" target="_blank" rel="noopener noreferrer">Pinned Source (dd51858) &#8599;</a>
        <a class="btn" href="/map">Back to Live /map &rarr;</a>
      </div>
    </section>

    <section class="grid grid-3" style="margin-bottom:18px;" id="di-summary-cards">
      <div class="card" style="border-color:rgba(56,189,248,0.45);">
        <div class="muted mono" style="font-size:0.75rem;">CELLGEMMA (PUBLISHED MLX-8BIT)</div>
        <div style="font-size:1.85rem;font-weight:800;color:var(--cyan);" id="di-mean-model">0.110</div>
        <div class="muted" style="font-size:0.80rem;">Mean Pearson r across 20 K562 knockdowns</div>
      </div>
      <div class="card" style="border-color:rgba(251,191,36,0.45);">
        <div class="muted mono" style="font-size:0.75rem;">SHIPPED MEAN-SHIFT BASELINE</div>
        <div style="font-size:1.85rem;font-weight:800;color:var(--amber);" id="di-mean-shift">0.152</div>
        <div class="muted" style="font-size:0.80rem;">Shipped reference shift baseline mean</div>
      </div>
      <div class="card" style="border-color:rgba(52,211,153,0.45);">
        <div class="muted mono" style="font-size:0.75rem;">OTHER-K562 MEAN BASELINE</div>
        <div style="font-size:1.85rem;font-weight:800;color:var(--emerald);" id="di-mean-k562">0.170</div>
        <div class="muted" style="font-size:0.80rem;">Leave-one-out K562 perturbation mean</div>
      </div>
    </section>

    <section class="card" style="margin-bottom:18px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:12px;">
        <div>
          <h2 style="margin:0;font-size:1.15rem;">Select Any of the 20 K562 Knockdowns</h2>
          <div class="muted" style="font-size:0.82rem;">Click a row to inspect per-gene correlations vs. both baselines and emission completeness.</div>
        </div>
        <select id="di-gene-select" style="max-width:220px;padding:7px 10px;font-size:0.86rem;">
          <option value="">Select a gene...</option>
        </select>
      </div>

      <div id="di-gene-detail" class="card" style="display:none;background:var(--surface-2);border-color:rgba(2,132,199,0.4);margin-bottom:14px;"></div>

      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Gene</th>
              <th>Split</th>
              <th>Strong?</th>
              <th>CellGemma r</th>
              <th>Shipped Shift r</th>
              <th>Other-K562 Mean r</th>
              <th>Ended</th>
              <th>Valid</th>
              <th>Listed</th>
            </tr>
          </thead>
          <tbody id="di-table-tbody">
            <tr><td colspan="9" class="muted mono" style="text-align:center;">Loading 20 K562 knockdowns...</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <section class="card" style="margin-bottom:24px;">
      <h2 style="margin:0 0 8px;font-size:1.05rem;">Credits, Upstream Measurement, LICENSE &amp; NOTICE</h2>
      <p class="muted" style="font-size:0.84rem;margin:0 0 10px;">
        <strong>Label:</strong> CPU rescoring of published outputs from <a href="https://github.com/di-omics/cellgemma-k562/tree/dd51858" target="_blank" rel="noopener noreferrer" style="color:var(--cyan);">di-omics/cellgemma-k562 @ dd51858</a>.
        Upstream wet-lab measurements: <strong>Replogle et al. 2022 K562 Perturb-seq / Virtual Cell Challenge</strong>.
        Original repository LICENSE (MIT) and Google DeepMind CellGemma NOTICE (Apache-2.0) are preserved verbatim below.
      </p>
      <details style="margin-bottom:8px;">
        <summary style="cursor:pointer;font-weight:700;color:var(--cyan);">View Preserved NOTICE (Google DeepMind Apache-2.0 Attribution)</summary>
        <pre id="di-notice-pre" style="margin-top:8px;padding:12px;background:var(--surface-2);border-radius:8px;font-size:0.78rem;overflow-x:auto;"></pre>
      </details>
      <details>
        <summary style="cursor:pointer;font-weight:700;color:var(--cyan);">View Preserved LICENSE (di-omics MIT License)</summary>
        <pre id="di-license-pre" style="margin-top:8px;padding:12px;background:var(--surface-2);border-radius:8px;font-size:0.78rem;overflow-x:auto;"></pre>
      </details>
    </section>

    <script>
      (function () {
        const el = (id) => document.getElementById(id);
        const esc = (s) => String(s ?? "").replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
        let genes = [];

        function selectGene(sym) {
          const g = genes.find((x) => x.gene === sym);
          if (!g) return;
          el("di-gene-select").value = g.gene;
          const beatsShift = g.model > g.shipped_shift;
          const beatsMean = g.model > g.k562_mean;
          el("di-gene-detail").style.display = "block";
          el("di-gene-detail").innerHTML =
            '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">' +
              '<strong style="font-size:1.08rem;">' + esc(g.gene) + ' (' + esc(g.vcc_list) + (g.strong === "True" ? ' · Strong Perturbation' : '') + ')</strong>' +
              '<span class="badge ' + (beatsMean ? 'badge-consensus' : '') + '">' + (beatsMean ? 'Beats Both Baselines' : (beatsShift ? 'Beats Shipped Shift' : 'Below Mean-Shift Baselines')) + '</span>' +
            '</div>' +
            '<div class="mono" style="font-size:0.82rem;color:#cbd5e1;">' +
              'CellGemma r: <strong style="color:var(--cyan);">' + g.model.toFixed(4) + '</strong> &middot; ' +
              'Shipped Shift r: <strong style="color:var(--amber);">' + g.shipped_shift.toFixed(4) + '</strong> &middot; ' +
              'Other-K562 Mean r: <strong style="color:var(--emerald);">' + g.k562_mean.toFixed(4) + '</strong> &middot; ' +
              'Wrong-Gene Mean r: ' + g.wrong_gene_mean.toFixed(4) + '<br/>' +
              'Ended: ' + esc(g.ended) + ' &middot; Valid fraction: ' + g.valid.toFixed(3) + ' &middot; Listed genes: ' + esc(g.listed) +
              ' &middot; Target down: ' + esc(g.target_down) + ' &middot; Target up: ' + esc(g.target_up) +
            '</div>';
        }

        fetch("/api/di-omics").then((r) => r.json()).then((d) => {
          genes = d.genes || [];
          if (d.overall_means) {
            el("di-mean-model").textContent = Number(d.overall_means.model).toFixed(3);
            el("di-mean-shift").textContent = Number(d.overall_means.shipped_shift).toFixed(3);
            el("di-mean-k562").textContent = Number(d.overall_means.k562_mean).toFixed(3);
          }
          el("di-notice-pre").textContent = d.notice || "";
          el("di-license-pre").textContent = d.license || "";
          const sel = el("di-gene-select");
          genes.forEach((g) => {
            const opt = document.createElement("option");
            opt.value = g.gene;
            opt.textContent = g.gene + " (r=" + g.model.toFixed(3) + ")";
            sel.appendChild(opt);
          });
          sel.addEventListener("change", () => selectGene(sel.value));
          el("di-table-tbody").innerHTML = genes.map((g) =>
            '<tr style="cursor:pointer;" data-gene="' + esc(g.gene) + '">' +
              '<td><strong>' + esc(g.gene) + '</strong></td>' +
              '<td class="mono muted">' + esc(g.vcc_list) + '</td>' +
              '<td class="mono">' + esc(g.strong) + '</td>' +
              '<td class="mono" style="color:var(--cyan);font-weight:700;">' + g.model.toFixed(4) + '</td>' +
              '<td class="mono" style="color:var(--amber);">' + g.shipped_shift.toFixed(4) + '</td>' +
              '<td class="mono" style="color:var(--emerald);">' + g.k562_mean.toFixed(4) + '</td>' +
              '<td class="mono">' + esc(g.ended) + '</td>' +
              '<td class="mono">' + g.valid.toFixed(3) + '</td>' +
              '<td class="mono">' + esc(g.listed) + '</td>' +
            '</tr>'
          ).join("");
          document.querySelectorAll("#di-table-tbody tr[data-gene]").forEach((tr) => {
            tr.addEventListener("click", () => selectGene(tr.getAttribute("data-gene")));
          });
          if (genes.length) selectGene("MAX");
        });
      })();
    </script>
  `;
}
