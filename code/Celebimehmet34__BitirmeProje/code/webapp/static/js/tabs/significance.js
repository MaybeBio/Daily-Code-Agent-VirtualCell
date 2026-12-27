// Page 10 — Statistical Significance Analysis (McNemar pairwise test + Friedman-Nemenyi CD diagram).
import { api } from "../api.js";
import { state } from "../state.js";
import { card, clear, cssVar, dataTable, el, fmt, kindBadge, kindColor, notice, seg, select, toast } from "../ui.js";
import { tile } from "./classification.js";

function fmtP(p) {
  if (p === null || p === undefined || Number.isNaN(p)) return "–";
  if (p < 0.0001) return "<0.0001";
  if (p < 0.001) return "<0.001";
  return p.toFixed(4);
}

function fmtSigned(v, digits = 2) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  const sign = v > 0 ? "+" : "";
  return `${sign}${v.toFixed(digits)}`;
}

export function renderSignificance(view) {
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "12. İstatistiksel Anlamlılık"),
    el("p", {}, "Modeller arasındaki performans farklarının rastlantısal mı yoksa istatistiksel olarak anlamlı mı olduğunu iki düzeyde sınar: çoklu veri seti Friedman–Nemenyi Kritik Fark (CD) testi ve hücre düzeyinde ikili McNemar testi."))));

  const root = el("div", {}, el("div", { class: "muted" }, "İstatistiksel analiz metaverileri yükleniyor…"));
  view.append(root);

  api.sigMeta(state.dsId || null).then((meta) => {
    clear(root);
    const friedmanHost = el("div");
    const mcnemarHost = el("div");
    root.append(friedmanHost, mcnemarHost);
    buildFriedmanSection(friedmanHost, meta);
    buildMcNemarSection(mcnemarHost, meta);
  }).catch((e) => {
    clear(root).append(notice("bad", `İstatistiksel anlamlılık yüklenemedi: ${e.message}`));
  });
}

// =====================================================================
// Section A: Multi-dataset Friedman + Nemenyi + Vector SVG CD Diagram
// =====================================================================
function buildFriedmanSection(host, meta) {
  let scope = "6xall";
  let metric = "macro_f1";
  let classifier = "best";
  let alpha = 0.05;

  const body = el("div");
  const clfWrap = el("span", { class: "row" });
  const clfSel = select([
    { value: "best", label: "En iyi sınıflandırıcı" },
    ...meta.classifiers.map((c) => ({ value: c, label: c })),
  ], classifier, (v) => { classifier = v; load(); });
  clfWrap.append(clfSel);

  const controls = el("div", { class: "row", style: { gap: "10px", flexWrap: "wrap" } },
    seg(meta.scopes, scope, (v) => { scope = v; load(); }),
    seg(meta.metrics, metric, (v) => {
      metric = v;
      clfWrap.hidden = metric === "overall_scib";
      load();
    }),
    clfWrap,
    seg([{ value: 0.05, label: "α = 0.05" }, { value: 0.10, label: "α = 0.10" }], alpha, (v) => { alpha = Number(v); load(); }),
  );

  const sec = card(
    "Çoklu Veri Seti Friedman + Nemenyi Testi & Kritik Fark (CD) Diyagramı",
    "Hazır benchmark sonuçları üzerinden modellerin veri setleri arası ortalama sıralamasını (rank) ve istatistiksel olarak denk model gruplarını gösterir. Aktif veri seti seçilmeden de kullanılabilir.",
    controls,
    el("div", { class: "mt" }, body),
  );
  host.append(sec);

  async function load() {
    clear(body).append(el("div", { class: "muted" }, "Friedman–Nemenyi hesaplanıyor…"));
    try {
      const d = await api.sigFriedman({ scope, metric, classifier, alpha });
      clear(body);
      renderFriedmanData(body, d);
    } catch (e) {
      clear(body).append(notice("bad", `Friedman testi hesaplanamadı: ${e.message}`));
    }
  }
  load();
}

function renderFriedmanData(host, d) {
  const fr = d.friedman;
  const nem = d.nemenyi;
  const top = d.models[0];

  if (d.note) {
    host.append(notice(d.scope === "3xall" ? "warn" : "info", d.note));
  }

  host.append(el("div", { class: "tiles mt" },
    tile("Friedman χ²", `${fmt.f2(fr.chi2)} (${fr.stars})`, `p = ${fmtP(fr.p_value)} · N=${d.n_datasets}, k=${d.k_models}`),
    tile("Iman–Davenport F", fr.iman_davenport_f != null ? `${fmt.f2(fr.iman_davenport_f)} (${fr.iman_davenport_stars})` : "∞", `p = ${fmtP(fr.iman_davenport_p)}`),
    tile("Nemenyi Kritik Fark (CD)", fmt.f2(nem.cd), `q_α = ${fmt.f2(nem.q_alpha)} · α = ${d.alpha}`),
    tile("En iyi ortalama sıra", top.name, `Ort. sıra ${fmt.f2(top.mean_rank)} · ort. ${fmt.f4(top.mean_score)}`)));

  // ---- Vector SVG CD Diagram card
  const svgNode = createCdDiagramSvg(d);
  const cdCard = card(
    `Critical Difference (CD) Diyagramı — ${d.scope_label} (${d.metric_label})`,
    "Ortalama sıra 1'e yaklaştıkça model daha iyidir. Kalın yatay çizgiyle bağlanan modeller arasında Nemenyi testine göre istatistiksel olarak anlamlı fark yoktur (|rᵢ − rⱼ| < CD).",
  );
  const dlRow = el("div", { class: "btn-row" },
    el("button", { class: "btn small", type: "button", onclick: () => downloadSvg(svgNode, `cd_diyagram_${d.scope}_${d.metric}.svg`) }, "⬇ SVG indir"),
    el("button", { class: "btn small", type: "button", onclick: () => downloadSvgAsPng(svgNode, `cd_diyagram_${d.scope}_${d.metric}.png`) }, "⬇ PNG indir"),
  );
  cdCard.querySelector(".card-head").append(dlRow);

  const legend = el("div", { class: "legend" },
    ["foundation", "baseline", "harmony"].filter((k) => d.models.some((m) => m.kind === k)).map((k) =>
      el("span", {}, el("span", { class: "sw", style: { background: kindColor(k) } }),
        k === "foundation" ? "Foundation model" : k === "harmony" ? "Batch düzeltme" : "Taban / üretken")));
  cdCard.append(legend, el("div", { class: "cd-wrap" }, svgNode));

  // Concise interpretation box
  const sigText = fr.p_value < d.alpha
    ? `Friedman testi modeller arasında istatistiksel olarak anlamlı bir genel fark bulmuştur (χ² = ${fmt.f2(fr.chi2)}, p = ${fmtP(fr.p_value)}).`
    : `Friedman testi α = ${d.alpha} düzeyinde anlamlı bir genel fark göstermemiştir (p = ${fmtP(fr.p_value)}).`;
  const cliqueText = nem.clique_names.length
    ? `Nemenyi CD = ${fmt.f2(nem.cd)} altında istatistiksel olarak ayırt edilemeyen ${nem.clique_names.length} grup (clique) tespit edilmiştir.`
    : `Tüm model çiftleri arasındaki sıra farkı CD = ${fmt.f2(nem.cd)} eşiğini aşmaktadır.`;
  cdCard.append(el("div", { class: "explain mt" }, el("b", {}, "Özet bulgu: "), `${sigText} ${cliqueText}`));
  host.append(cdCard);

  // ---- Per-dataset scores and ranks table
  const rows = d.models.map((m, mi) => {
    const r = { model: m.name, kind: m.kind, mean_rank: m.mean_rank, mean_score: m.mean_score };
    d.datasets.forEach((ds, di) => {
      r[`ds_${di}`] = d.score_matrix[di][mi];
      r[`rk_${di}`] = d.rank_matrix[di][mi];
    });
    return r;
  });
  const cols = [
    { key: "model", label: "Model" },
    { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
    { key: "mean_rank", label: "Ort. Sıra", num: true, fmt: fmt.f2, best: "min" },
    { key: "mean_score", label: `Ort. ${d.metric_label}`, num: true, fmt: fmt.f4, heat: "col", best: "max" },
    ...d.datasets.map((ds, di) => ({
      key: `ds_${di}`,
      label: ds.label,
      num: true,
      heat: "col",
      best: "max",
      render: (v, row) => `${fmt.f4(v)} (#${row[`rk_${di}`]})`,
    })),
  ];
  host.append(card(
    "Veri seti bazında skor ve sıralamalar",
    "Parantez içindeki (#) değer her veri seti içindeki sırayı gösterir (1 = en yüksek skor).",
    dataTable(cols, rows, { sortKey: "mean_rank", sortDir: 1, filename: `friedman_${d.scope}_${d.metric}.csv` }),
  ));
}

function createCdDiagramSvg(d) {
  const ns = "http://www.w3.org/2000/svg";
  const sEl = (tag, attrs = {}, text = null) => {
    const n = document.createElementNS(ns, tag);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, String(v));
    if (text !== null) n.textContent = String(text);
    return n;
  };

  const k = d.k_models;
  const cd = d.nemenyi.cd;
  const cliques = d.nemenyi.cliques || [];
  const models = d.models;

  const W = 900;
  const padL = 225;
  const padR = 225;
  const axisX1 = padL;
  const axisX2 = W - padR;
  const axisW = axisX2 - axisX1;
  const xOf = (rank) => axisX1 + ((rank - 1) / Math.max(1, k - 1)) * axisW;

  const leftCount = Math.ceil(k / 2);
  const rightCount = k - leftCount;
  const maxSide = Math.max(leftCount, rightCount);
  const rowStep = 23;
  const axisY = 66;
  const cliqueTop = axisY + 18;
  const cliqueStep = 10;
  const cliqueBlockH = cliques.length ? cliques.length * cliqueStep + 14 : 14;
  const labelsTop = cliqueTop + cliqueBlockH + 10;
  const H = labelsTop + maxSide * rowStep + 20;

  const fg = cssVar("--text-primary") || "#191919";
  const fgSec = cssVar("--text-secondary") || "#5f6670";
  const accent = cssVar("--accent") || "#257de0";
  const surface = cssVar("--surface-1") || "#ffffff";
  const border = cssVar("--border") || "#d0d5dd";

  const svg = sEl("svg", {
    xmlns: ns,
    viewBox: `0 0 ${W} ${H}`,
    width: W,
    height: H,
    style: "width:100%;height:auto;display:block;font-family:'Segoe UI',system-ui,sans-serif;",
  });

  // Clean background rect (helpful for PNG export)
  svg.append(sEl("rect", { x: 0, y: 0, width: W, height: H, fill: surface, rx: 6 }));

  // Top CD bar (clamped to axis width with visual indicator if CD >= k-1)
  const cdPx = Math.min(axisW, (cd / Math.max(1, k - 1)) * axisW);
  const cdY = 26;
  svg.append(sEl("line", { x1: axisX1, y1: cdY, x2: axisX1 + cdPx, y2: cdY, stroke: accent, "stroke-width": 2.4 }));
  svg.append(sEl("line", { x1: axisX1, y1: cdY - 5, x2: axisX1, y2: cdY + 5, stroke: accent, "stroke-width": 2 }));
  svg.append(sEl("line", { x1: axisX1 + cdPx, y1: cdY - 5, x2: axisX1 + cdPx, y2: cdY + 5, stroke: accent, "stroke-width": 2 }));
  svg.append(sEl("text", {
    x: axisX1 + cdPx / 2, y: cdY - 8, "text-anchor": "middle", fill: accent, "font-size": 12, "font-weight": 600,
  }, `CD = ${cd.toFixed(2)} (α=${d.alpha})`));

  svg.append(sEl("text", {
    x: axisX2, y: cdY - 6, "text-anchor": "end", fill: fgSec, "font-size": 11.5,
  }, "← Daha iyi (1 = En iyi sıra)"));

  // Main rank axis
  svg.append(sEl("line", { x1: axisX1, y1: axisY, x2: axisX2, y2: axisY, stroke: fg, "stroke-width": 1.6 }));
  for (let r = 1; r <= k; r++) {
    const x = xOf(r);
    svg.append(sEl("line", { x1: x, y1: axisY - 6, x2: x, y2: axisY, stroke: fg, "stroke-width": 1.3 }));
    svg.append(sEl("text", {
      x, y: axisY - 10, "text-anchor": "middle", fill: fgSec, "font-size": 11.5, "font-weight": 500,
    }, r));
  }

  // Model callout elbows: first half go left, second half go right
  const leftModels = models.slice(0, leftCount);
  const rightModels = models.slice(leftCount);

  leftModels.forEach((m, i) => {
    const mx = xOf(m.mean_rank);
    const ly = labelsTop + i * rowStep;
    const col = kindColor(m.kind) || accent;
    const elbowX = axisX1 - 14;
    svg.append(sEl("path", {
      d: `M ${mx} ${axisY} L ${mx} ${ly} L ${elbowX} ${ly}`,
      fill: "none", stroke: border, "stroke-width": 1.25,
    }));
    svg.append(sEl("circle", { cx: mx, cy: axisY, r: 4, fill: col, stroke: surface, "stroke-width": 1.2 }));
    svg.append(sEl("circle", { cx: elbowX - 6, cy: ly, r: 3.5, fill: col }));
    svg.append(sEl("text", {
      x: elbowX - 14, y: ly + 4, "text-anchor": "end", fill: fg, "font-size": 12, "font-weight": i === 0 ? 700 : 500,
    }, `${m.name} (${m.mean_rank.toFixed(2)})`));
  });

  // Reverse right side so worst rank connects cleanly without crossing
  [...rightModels].reverse().forEach((m, revIdx) => {
    const mx = xOf(m.mean_rank);
    const ly = labelsTop + revIdx * rowStep;
    const col = kindColor(m.kind) || accent;
    const elbowX = axisX2 + 14;
    svg.append(sEl("path", {
      d: `M ${mx} ${axisY} L ${mx} ${ly} L ${elbowX} ${ly}`,
      fill: "none", stroke: border, "stroke-width": 1.25,
    }));
    svg.append(sEl("circle", { cx: mx, cy: axisY, r: 4, fill: col, stroke: surface, "stroke-width": 1.2 }));
    svg.append(sEl("circle", { cx: elbowX + 6, cy: ly, r: 3.5, fill: col }));
    svg.append(sEl("text", {
      x: elbowX + 14, y: ly + 4, "text-anchor": "start", fill: fg, "font-size": 12, "font-weight": 500,
    }, `(${m.mean_rank.toFixed(2)}) ${m.name}`));
  });

  // Clique bars (drawn on top of vertical stems for clear readability)
  cliques.forEach(([a, b], ci) => {
    const x1 = xOf(models[a].mean_rank) - 4;
    const x2 = xOf(models[b].mean_rank) + 4;
    const cy = cliqueTop + ci * cliqueStep;
    svg.append(sEl("line", {
      x1, y1: cy, x2, y2: cy, stroke: fg, "stroke-width": 3.4, "stroke-linecap": "round",
    }));
  });

  return svg;
}

function downloadSvg(svgNode, filename) {
  const xml = new XMLSerializer().serializeToString(svgNode);
  const blob = new Blob([xml], { type: "image/svg+xml;charset=utf-8" });
  const a = el("a", { href: URL.createObjectURL(blob), download: filename });
  document.body.append(a); a.click(); a.remove();
}

function downloadSvgAsPng(svgNode, filename) {
  const xml = new XMLSerializer().serializeToString(svgNode);
  const svgBlob = new Blob([xml], { type: "image/svg+xml;charset=utf-8" });
  const url = URL.createObjectURL(svgBlob);
  const img = new Image();
  img.onload = () => {
    const scale = 2;
    const w = Number(svgNode.getAttribute("width")) || 900;
    const h = Number(svgNode.getAttribute("height")) || 320;
    const canvas = document.createElement("canvas");
    canvas.width = w * scale;
    canvas.height = h * scale;
    const ctx = canvas.getContext("2d");
    ctx.scale(scale, scale);
    ctx.drawImage(img, 0, 0, w, h);
    URL.revokeObjectURL(url);
    const a = el("a", { href: canvas.toDataURL("image/png"), download: filename });
    document.body.append(a); a.click(); a.remove();
  };
  img.onerror = () => {
    URL.revokeObjectURL(url);
    toast("PNG dışa aktarılamadı", true);
  };
  img.src = url;
}

// =====================================================================
// Section B: Pairwise McNemar Test (OOF predictions heatmap)
// =====================================================================
function buildMcNemarSection(host, meta) {
  const dsOptions = [];
  if (meta.active_dataset) {
    const a = meta.active_dataset;
    const hasCustom = a.oof_runs.length > 0;
    const suffix = hasCustom ? " (kayıtlı OOF)" : a.builtin_fallback ? " (hazır benchmark OOF)" : " (OOF için Sınıflandırma gerekli)";
    dsOptions.push({ value: `dataset::${a.id}`, label: `Aktif: ${a.name}${suffix}` });
  }
  for (const b of meta.builtin_datasets) {
    dsOptions.push({ value: `builtin::${b.key}`, label: `Hazır: ${b.label}` });
  }

  let selectedDs = dsOptions[0]?.value || "builtin::kang";
  let classifier = "LogReg";
  let correction = "holm";

  const body = el("div");
  const controls = el("div", { class: "row", style: { gap: "10px", flexWrap: "wrap" } },
    select(dsOptions, selectedDs, (v) => { selectedDs = v; load(); }),
    seg(meta.classifiers.map((c) => ({ value: c, label: c })), classifier, (v) => { classifier = v; load(); }),
    seg([
      { value: "holm", label: "Holm-Bonferroni" },
      { value: "fdr_bh", label: "BH-FDR" },
    ], correction, (v) => { correction = v; load(); }),
  );

  const sec = card(
    "İkili McNemar Testi (Hücre Düzeyinde Anlamlılık)",
    "Aynı hücreler üzerindeki kat-dışı (OOF) tahmin anlaşmazlıklarını (b: A doğru / B yanlış, c: A yanlış / B doğru) karşılaştırır. b+c < 25 için exact binomial, aksi halde süreklilik düzeltmeli χ² testi uygulanır.",
    controls,
    el("div", { class: "mt" }, body),
  );
  host.append(sec);

  async function load() {
    clear(body).append(el("div", { class: "muted" }, "McNemar matrisi hesaplanıyor…"));
    const [source, dataset] = selectedDs.split("::");
    try {
      const d = await api.sigMcNemar({ source, dataset, classifier, correction });
      clear(body);
      renderMcNemarData(body, d);
    } catch (e) {
      clear(body).append(notice("warn", e.message));
    }
  }
  load();
}

function renderMcNemarData(host, d) {
  const s = d.summary;
  if (d.note) host.append(notice("info", d.note));

  host.append(el("div", { class: "tiles mt" },
    tile("En iyi model", s.best_method, `Makro F1 ${fmt.f4(s.best_macro_f1)} · Doğr. ${fmt.f4(s.best_accuracy)}`),
    tile("Anlamlı fark (p < 0.05)", `${s.n_sig_05} / ${s.n_pairs}`, `p<0.01: ${s.n_sig_01} · p<0.001: ${s.n_sig_001}`),
    tile("Ayırt edilemeyen (ns)", `${s.n_ns} / ${s.n_pairs}`, `Düzeltme: ${d.correction_label}`),
    tile("Test dağılımı", `${fmt.int(d.n_cells)} hücre`, `Exact: ${s.n_exact_binomial} · χ²(cc): ${s.n_chi2_cc}`)));

  // Legend for significance cells
  const sigLegend = el("div", { class: "legend" },
    el("span", {}, el("span", { class: "sw sig-sw sig-3" }), "p < 0.001 (***)"),
    el("span", {}, el("span", { class: "sw sig-sw sig-2" }), "p < 0.01 (**)"),
    el("span", {}, el("span", { class: "sw sig-sw sig-1" }), "p < 0.05 (*)"),
    el("span", {}, el("span", { class: "sw sig-sw sig-0" }), "Anlamlı değil (ns)"),
    el("span", { class: "muted small" }, "· Hücreye tıklayınca ayrıntı altta görünür"),
  );

  const inspectBox = el("div", { class: "explain mt", style: { display: "none" } });
  const methods = d.methods;
  const thead = el("thead", {}, el("tr", {},
    el("th", {}, "Model A \\ Model B"),
    methods.map((m) => el("th", { class: "num", title: `${m} (F1=${fmt.f4(d.method_scores[m].macro_f1)})` }, m)),
  ));

  const tbody = el("tbody", {}, methods.map((ma, i) => el("tr", {},
    el("th", { style: { textAlign: "left" } },
      el("span", { class: "kind-dot", style: { background: kindColor(d.method_scores[ma].kind), marginRight: "6px" } }),
      ma,
      el("span", { class: "muted small", style: { marginLeft: "6px", fontWeight: 400 } }, fmt.f4(d.method_scores[ma].macro_f1)),
    ),
    methods.map((mb, j) => {
      if (i === j) return el("td", { class: "sig-cell sig-diag" }, "—");
      const pa = d.p_adj_matrix[i][j];
      const pr = d.p_raw_matrix[i][j];
      const st = d.stars_matrix[i][j];
      const b = d.b_matrix[i][j];
      const c = d.c_matrix[i][j];
      const adiff = d.acc_diff_matrix[i][j];
      const fdiff = d.f1_diff_matrix[i][j];
      const tName = d.test_matrix[i][j] === "exact_binomial" ? "Exact binomial" : "χ² (süreklilik düz.)";
      const lvl = pa < 0.001 ? "sig-3" : pa < 0.01 ? "sig-2" : pa < 0.05 ? "sig-1" : "sig-0";
      const tip = `${ma} vs ${mb}\n` +
        `b (A✓ B✗) = ${b}, c (A✗ B✓) = ${c} (toplam anlaşmazlık = ${b + c})\n` +
        `Doğruluk farkı (A−B): ${fmtSigned(adiff * 100, 2)} puan · Makro F1 farkı: ${fmtSigned(fdiff * 100, 2)} puan\n` +
        `p_ham = ${fmtP(pr)}, p_düz (${d.correction_label}) = ${fmtP(pa)} (${st}) · ${tName}`;
      const td = el("td", {
        class: `sig-cell ${lvl}`,
        title: tip,
        onclick: () => {
          inspectBox.style.display = "block";
          clear(inspectBox).append(
            el("b", {}, `${ma} vs ${mb}`),
            ` — b (A✓ B✗) = ${b}, c (A✗ B✓) = ${c} | Doğruluk farkı: ${fmtSigned(adiff * 100, 2)} puan | Makro F1 farkı: ${fmtSigned(fdiff * 100, 2)} puan | p_ham = ${fmtP(pr)} | p_düz = ${fmtP(pa)} (${st}) [${tName}]`,
          );
        },
      }, el("div", { class: "sig-star" }, st), el("div", { class: "sig-p" }, fmtP(pa)));
      return td;
    }),
  )));

  host.append(
    sigLegend,
    el("div", { class: "table-wrap" }, el("table", { class: "data matrix" }, thead, tbody)),
    inspectBox,
  );

  // Pair details table with CSV export
  const pairRows = d.pairs.map((r) => ({
    ...r,
    test_lbl: r.test === "exact_binomial" ? "Exact binomial" : "χ² (cc)",
    acc_diff_pts: r.acc_diff * 100,
    f1_diff_pts: r.f1_diff * 100,
  }));
  host.append(el("div", { class: "mt" }, card(
    "İkili Karşılaştırma Tablosu",
    `Sıralama: düzeltilmiş p-değerine göre (${d.correction_label}).`,
    dataTable([
      { key: "method_a", label: "Model A" },
      { key: "method_b", label: "Model B" },
      { key: "b", label: "b (A✓ B✗)", num: true, fmt: fmt.int },
      { key: "c", label: "c (A✗ B✓)", num: true, fmt: fmt.int },
      { key: "acc_diff_pts", label: "Δ Doğr. (puan)", num: true, render: (v) => fmtSigned(v, 2) },
      { key: "f1_diff_pts", label: "Δ F1 (puan)", num: true, render: (v) => fmtSigned(v, 2) },
      { key: "p_raw", label: "p (ham)", num: true, render: (v) => fmtP(v) },
      { key: "p_adj", label: "p (düz.)", num: true, render: (v) => fmtP(v) },
      { key: "stars", label: "Anlamlılık" },
      { key: "test_lbl", label: "Test" },
    ], pairRows, { sortKey: "p_adj", sortDir: 1, maxHeight: "360px", filename: `mcnemar_${d.dataset_key || d.dataset_id}_${d.classifier}.csv` }),
  )));
}
