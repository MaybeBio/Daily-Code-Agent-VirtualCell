// Page 4 — Leak-Free LOGO LoRA Fine-Tuning vs. Zero-Shot Comparison.
import { api } from "../api.js";
import { barChart, destroyAllCharts, mount, seriesColor } from "../charts.js";
import { state } from "../state.js";
import { card, clear, cssVar, dataTable, el, fmt, notice, seg, select, toast } from "../ui.js";
import { tile } from "./classification.js";

const destroyIn = (node) => node.querySelectorAll("canvas").forEach((c) => Chart.getChart(c)?.destroy());
const MODEL_ORDER = ["geneformer_v1", "geneformer_v2", "cellplm"];
const CLFS = ["kNN-5", "LogReg", "SVM-RBF", "MLP"];

function fmtSignedPts(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  const pts = v * 100;
  return `${pts >= 0 ? "+" : ""}${fmt.f2(pts)}`;
}

function fmtP(p) {
  if (p === null || p === undefined || Number.isNaN(p)) return "–";
  if (p < 0.0001) return "<0.0001";
  if (p < 0.001) return "<0.001";
  return p.toFixed(4);
}

function fmtTime(sec) {
  if (sec == null) return "–";
  if (sec < 60) return `${fmt.f2(sec)} sn`;
  return `${(sec / 60).toFixed(1)} dk`;
}

function fmtParams(n) {
  if (n == null) return "–";
  if (n >= 1e6) return `${(n / 1e6).toFixed(2)}M`;
  if (n >= 1e3) return `${(n / 1e3).toFixed(1)}K`;
  return String(n);
}

// Dashed reference line plugin for Chart.js
const refLinesPlugin = {
  id: "ftRefLines",
  afterDatasetsDraw(chart, _args, opts) {
    if (!opts || !opts.lines || !opts.lines.length) return;
    const { ctx, chartArea, scales } = chart;
    const yScale = scales.y;
    if (!yScale) return;
    ctx.save();
    for (const ln of opts.lines) {
      if (ln.value == null) continue;
      const y = yScale.getPixelForValue(ln.value);
      if (y < chartArea.top || y > chartArea.bottom) continue;
      ctx.beginPath();
      ctx.setLineDash(ln.dash || [6, 4]);
      ctx.strokeStyle = ln.color;
      ctx.lineWidth = 1.8;
      ctx.moveTo(chartArea.left, y);
      ctx.lineTo(chartArea.right, y);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = ln.color;
      ctx.font = `600 11px ${Chart.defaults.font.family}`;
      ctx.textAlign = ln.align || "right";
      const tx = ln.align === "left" ? chartArea.left + 6 : chartArea.right - 6;
      ctx.fillText(ln.label, tx, y - 5);
    }
    ctx.restore();
  },
};

function exportCanvasPng(host, filename) {
  const c = host.querySelector("canvas");
  if (!c) { toast("Dışa aktarılacak grafik bulunamadı", true); return; }
  const out = document.createElement("canvas");
  out.width = c.width;
  out.height = c.height;
  const ctx = out.getContext("2d");
  ctx.fillStyle = cssVar("--surface-1") || "#ffffff";
  ctx.fillRect(0, 0, out.width, out.height);
  ctx.drawImage(c, 0, 0);
  const a = el("a", { href: out.toDataURL("image/png"), download: filename });
  document.body.append(a); a.click(); a.remove();
}

function exportCanvasSvg(host, filename) {
  const c = host.querySelector("canvas");
  if (!c) { toast("Dışa aktarılacak grafik bulunamadı", true); return; }
  const dataUrl = c.toDataURL("image/png");
  const bg = cssVar("--surface-1") || "#ffffff";
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${c.width}" height="${c.height}" viewBox="0 0 ${c.width} ${c.height}">` +
    `<rect width="100%" height="100%" fill="${bg}"/>` +
    `<image href="${dataUrl}" width="${c.width}" height="${c.height}"/></svg>`;
  const blob = new Blob([svg], { type: "image/svg+xml;charset=utf-8" });
  const a = el("a", { href: URL.createObjectURL(blob), download: filename });
  document.body.append(a); a.click(); a.remove();
}

export function renderFineTuning(view) {
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "4. İnce Ayar (Fine-Tuning) — LoRA LOGO Kıyaslaması"),
    el("p", {}, "Geneformer V1 (10M), Geneformer V2 (104M) ve CellPLM (85M) modellerinin sızıntısız LOGO katlarında saf PyTorch LoRA (r=8, α=16) ile uçtan uca ince ayar sonrası başarımını Zero-Shot ve klasik tabanlarla kıyaslar."))));

  view.append(notice("info",
    "Sızıntısız protokol: Her LOGO katında model ağırlıkları orijinal ön-eğitim checkpoint'inden sıfırdan başlatılır; erken durdurma yalnızca eğitim katından ayrılan %15 iç doğrulama kümesiyle yapılır ve test donörü hiçbir aşamada görülmez."));

  const root = el("div", {}, el("div", { class: "muted" }, "Fine-tuning sonuçları yükleniyor…"));
  view.append(root);

  api.ftSummary().then((summary) => {
    clear(root);
    const dsMap = summary.datasets || {};
    const keys = ["kang", "pancreas", "lung"].filter((k) => dsMap[k]);
    if (!keys.length) {
      root.append(notice("warn", "Henüz ön-hesaplanmış fine-tuning sonucu bulunamadı. `python work/run_finetuning.py` çalıştırıldığında sonuçlar burada otomatik görünür."));
      return;
    }
    const activeKey = state.dsId && state.dsId.startsWith("builtin_") ? state.dsId.replace("builtin_", "") : null;
    let selected = keys.includes(activeKey) ? activeKey : keys[0];
    const body = el("div", { class: "mt" });
    const bar = el("div", { class: "row between mb" },
      el("div", { class: "row" },
        el("span", { class: "muted small" }, "Ana doku:"),
        seg(keys.map((k) => ({ value: k, label: dsMap[k].label })), selected, (v) => { selected = v; drawDataset(); })),
      el("span", { class: "muted small" }, "Aynı LoRA (r=8, α=16) + doğrusal başlık, RTX 4060 GPU"));
    root.append(bar, body);

    function drawDataset() {
      destroyAllCharts();
      clear(body);
      renderTissueView(body, dsMap[selected]);
    }
    drawDataset();
  }).catch((e) => {
    clear(root).append(notice("bad", `Fine-tuning sonuçları yüklenemedi: ${e.message}`));
  });
}

function renderTissueView(host, ds) {
  const mKeys = MODEL_ORDER.filter((k) => ds.models[k]);
  const models = mKeys.map((k) => ds.models[k]);
  const refs = ds.tissue_refs || {};

  // ---- 1. KPI Summary Cards per model
  const kpiGrid = el("div", { class: `grid cols-${Math.min(3, models.length)} mb` });
  for (const m of models) {
    const c = m.comparison;
    const mc = c.mcnemar_vs_best_zs || {};
    const df1 = c.delta_macro_f1;
    const badgeCls = df1 > 0.005 ? "good" : df1 < -0.005 ? "bad" : "info";
    const sigCls = mc.stars && mc.stars !== "ns" ? "info" : "";
    kpiGrid.append(el("div", { class: "tile" },
      el("div", { class: "row between" },
        el("span", { class: "label", style: { fontWeight: 600, color: "var(--text-primary)" } }, m.model_display),
        el("span", { class: `badge ${badgeCls}` }, `${fmtSignedPts(df1)} puan F1`)),
      el("div", { class: "value", style: { fontSize: "19px", marginTop: "6px" } },
        `${fmt.f4(m.zero_shot.best_macro_f1)} → ${fmt.f4(m.finetuned.macro_f1)}`),
      el("div", { class: "row mt", style: { gap: "6px" } },
        el("span", { class: "badge" }, `Δ AUC ${fmtSignedPts(c.delta_roc_auc)}p`),
        el("span", { class: `badge ${sigCls}` }, `McNemar: ${mc.stars || "ns"} (p=${fmtP(mc.p_raw)})`),
        el("span", { class: "badge" }, `Süre: ${fmtTime(m.cost.total_train_seconds)}`)),
      el("div", { class: "hint", style: { marginTop: "6px" } },
        `Zero-Shot en iyi: ${m.zero_shot.best_classifier} · Eğitilebilir: ${fmtParams(m.cost.trainable_params)} (%${m.cost.trainable_pct}) · VRAM ${m.cost.peak_vram_mb} MB`)));
  }
  host.append(kpiGrid);

  // ---- 2. Main Scale & Architecture Comparison Chart (with dashed reference lines + SVG/PNG export)
  let mainMetric = "macro_f1";
  let zsProbe = "best";
  const mainCard = card(
    `Zero-Shot vs. Fine-Tuned Kıyaslaması — ${ds.label}`,
    "Kesikli yatay çizgiler o dokudaki en iyi klasik taban ve en iyi Zero-Shot temel model referanslarını gösterir.",
  );
  const mainHost = el("div");
  const mainControls = el("div", { class: "row", style: { gap: "8px", flexWrap: "wrap" } },
    seg([{ value: "macro_f1", label: "Makro F1" }, { value: "roc_auc", label: "ROC-AUC (Makro)" }], mainMetric, (v) => { mainMetric = v; drawMain(); }),
    select([
      { value: "best", label: "Zero-Shot: En iyi sınıflandırıcı" },
      ...CLFS.map((c) => ({ value: c, label: `Zero-Shot: ${c}` })),
    ], zsProbe, (v) => { zsProbe = v; drawMain(); }),
    el("button", { class: "btn small", type: "button", onclick: () => exportCanvasPng(mainHost, `ft_kiyas_${ds.dataset}_${mainMetric}.png`) }, "⬇ PNG"),
    el("button", { class: "btn small", type: "button", onclick: () => exportCanvasSvg(mainHost, `ft_kiyas_${ds.dataset}_${mainMetric}.svg`) }, "⬇ SVG"),
  );
  mainCard.querySelector(".card-head").append(mainControls);
  mainCard.append(mainHost);

  function drawMain() {
    destroyIn(mainHost); clear(mainHost);
    const isF1 = mainMetric === "macro_f1";
    const zsVals = models.map((m) => {
      if (zsProbe === "best") return isF1 ? m.zero_shot.best_macro_f1 : m.zero_shot.best_roc_auc;
      const cl = m.zero_shot.classifiers[zsProbe];
      return cl ? (isF1 ? cl.macro_f1 : cl.roc_auc_macro_ovr) : null;
    });
    const ftVals = models.map((m) => isF1 ? m.finetuned.macro_f1 : m.finetuned.roc_auc_macro_ovr);
    const refClassic = refs.best_classic ? (isF1 ? refs.best_classic.macro_f1 : refs.best_classic.roc_auc) : null;
    const refFm = refs.best_zs_fm ? (isF1 ? refs.best_zs_fm.macro_f1 : refs.best_zs_fm.roc_auc) : null;
    const allNums = [...zsVals, ...ftVals, refClassic, refFm].filter((x) => typeof x === "number");
    const minY = Math.max(0, Math.floor((Math.min(...allNums) - 0.08) * 10) / 10);

    const text = cssVar("--text-secondary");
    const grid = cssVar("--grid");
    mount(mainHost, {
      type: "bar",
      data: {
        labels: models.map((m) => m.model_display),
        datasets: [
          { label: zsProbe === "best" ? "Zero-Shot (en iyi)" : `Zero-Shot (${zsProbe})`, data: zsVals, backgroundColor: seriesColor(0), borderRadius: 5, maxBarThickness: 48 },
          { label: "Fine-Tuned (LoRA)", data: ftVals, backgroundColor: seriesColor(2), borderRadius: 5, maxBarThickness: 48 },
        ],
      },
      options: {
        responsive: true,
        maintainAspectRatio: false,
        animation: { duration: 250 },
        plugins: {
          legend: { position: "top", align: "start", labels: { color: text, boxWidth: 12 } },
          ftRefLines: {
            lines: [
              refClassic != null ? { value: refClassic, color: seriesColor(1), dash: [6, 4], align: "left", label: `En iyi klasik taban (${refs.best_classic.name}: ${fmt.f4(refClassic)})` } : null,
              refFm != null ? { value: refFm, color: seriesColor(6), dash: [3, 3], align: "right", label: `En iyi Zero-Shot FM (${refs.best_zs_fm.name}: ${fmt.f4(refFm)})` } : null,
            ].filter(Boolean),
          },
        },
        scales: {
          x: { grid: { display: false }, ticks: { color: text } },
          y: { min: minY, max: 1.0, grid: { color: grid }, title: { display: true, text: isF1 ? "Makro F1" : "Makro OvR ROC-AUC", color: text }, ticks: { color: text } },
        },
      },
      plugins: [refLinesPlugin],
    }, "tall");
  }
  drawMain();

  // ---- Scale Story Banner (Geneformer V1 10M vs V2 104M)
  if (ds.scale_story) {
    const st = ds.scale_story;
    const gapMsg = st.ft_gap < st.zs_gap
      ? `V1 (10M) ile V2 (104M) arasındaki Zero-Shot Makro F1 farkı ${fmt.f2(st.zs_gap * 100)} puandan fine-tuning sonrası ${fmt.f2(st.ft_gap * 100)} puana daraldı (${fmtSignedPts(st.gap_change)} puan kapanma).`
      : `V1 (10M) ile V2 (104M) arasındaki Makro F1 farkı Zero-Shot'ta ${fmt.f2(st.zs_gap * 100)} puan iken fine-tuning sonrası ${fmt.f2(st.ft_gap * 100)} puan oldu.`;
    mainCard.append(el("div", { class: "explain mt" },
      el("b", {}, "Ölçek Hikayesi (10M vs. 104M): "),
      `${gapMsg} V1 kazancı ${fmtSignedPts(st.v1_gain)} puan (${fmt.f4(st.v1_zs_f1)} → ${fmt.f4(st.v1_ft_f1)}), V2 kazancı ${fmtSignedPts(st.v2_gain)} puan (${fmt.f4(st.v2_zs_f1)} → ${fmt.f4(st.v2_ft_f1)}).`));
  }
  host.append(mainCard);

  // ---- 3. 4-Classifier Zero-Shot vs Fine-Tuned + McNemar Detail Table
  const clfRows = models.map((m) => {
    const mc = m.comparison.mcnemar_vs_best_zs || {};
    const r = {
      model: m.model_display,
      ft_f1: m.finetuned.macro_f1,
      ft_auc: m.finetuned.roc_auc_macro_ovr,
      delta_f1_pts: m.comparison.delta_macro_f1 * 100,
      b: mc.b ?? null,
      c: mc.c ?? null,
      p_val: mc.p_raw ?? null,
      stars: mc.stars || "ns",
    };
    for (const cl of CLFS) r[cl] = m.zero_shot.classifiers[cl]?.macro_f1 ?? null;
    return r;
  });
  host.append(card(
    "4 Klasik Sınıflandırıcı (Zero-Shot) vs. Fine-Tuned + McNemar Anlamlılık",
    "McNemar sütunları Fine-Tuned tahminlerini aynı modelin en iyi Zero-Shot sınıflandırıcısıyla aynı hücreler üzerinde karşılaştırır (b: FT doğru / ZS yanlış, c: FT yanlış / ZS doğru).",
    dataTable([
      { key: "model", label: "Model" },
      ...CLFS.map((c) => ({ key: c, label: `ZS ${c}`, num: true, fmt: fmt.f4 })),
      { key: "ft_f1", label: "Fine-Tuned F1", num: true, fmt: fmt.f4, heat: "col", best: "max" },
      { key: "ft_auc", label: "FT ROC-AUC", num: true, fmt: fmt.f4, best: "max" },
      { key: "delta_f1_pts", label: "Δ F1 (puan)", num: true, render: (v) => `${v >= 0 ? "+" : ""}${fmt.f2(v)}` },
      { key: "b", label: "b (FT✓ ZS✗)", num: true, fmt: fmt.int },
      { key: "c", label: "c (FT✗ ZS✓)", num: true, fmt: fmt.int },
      { key: "p_val", label: "McNemar p", num: true, render: (v) => fmtP(v) },
      { key: "stars", label: "Anlamlılık" },
    ], clfRows, { sortKey: "ft_f1", filename: `ft_4clf_mcnemar_${ds.dataset}.csv` }),
  ));

  // ---- 4. Per-Class Delta F1 Chart
  let clsModelKey = mKeys[0];
  const clsCard = card(
    "Sınıf Bazında Kazanç (Δ F1 = Fine-Tuned − En İyi Zero-Shot, Puan)",
    "Yeşil çubuklar fine-tuning sonrası F1 kazanan hücre tiplerini, kırmızı çubuklar gerileyen sınıfları gösterir.",
  );
  const clsHost = el("div");
  clsCard.querySelector(".card-head").append(el("div", { class: "row", style: { gap: "8px" } },
    seg(models.map((m) => ({ value: m.model, label: m.model_display })), clsModelKey, (v) => { clsModelKey = v; drawPerClass(); }),
    el("button", { class: "btn small", type: "button", onclick: () => exportCanvasPng(clsHost, `ft_sinif_delta_${ds.dataset}_${clsModelKey}.png`) }, "⬇ PNG"),
    el("button", { class: "btn small", type: "button", onclick: () => exportCanvasSvg(clsHost, `ft_sinif_delta_${ds.dataset}_${clsModelKey}.svg`) }, "⬇ SVG"),
  ));
  clsCard.append(clsHost);
  function drawPerClass() {
    destroyIn(clsHost); clear(clsHost);
    const m = ds.models[clsModelKey];
    const pcs = [...(m.comparison.per_class || [])].sort((a, b) => b.delta_f1 - a.delta_f1);
    const vals = pcs.map((x) => Number((x.delta_f1 * 100).toFixed(2)));
    const bound = Math.max(2, Math.ceil(Math.max(...vals.map((v) => Math.abs(v))) * 1.2));
    barChart(clsHost, {
      labels: pcs.map((x) => `${x.class} (n=${x.support})`),
      series: [{ label: "Δ F1 (puan)", data: vals, colors: vals.map((v) => v >= 0 ? seriesColor(2) : seriesColor(7)) }],
      horizontal: true, min: -bound, max: bound, digits: 2, legend: false, height: pcs.length > 8 ? "tall" : "",
    });
  }
  drawPerClass();
  host.append(clsCard);

  // ---- 5. Representation Space (scIB Before/After) & Engineering Cost Table
  const scibRows = models.map((m) => ({
    model: m.model_display,
    zs_bio: m.zero_shot.scib.avg_bio,
    ft_bio: m.finetuned.scib.avg_bio,
    dbio: m.comparison.delta_avg_bio * 100,
    zs_batch: m.zero_shot.scib.avg_batch,
    ft_batch: m.finetuned.scib.avg_batch,
    dbatch: m.comparison.delta_avg_batch * 100,
    zs_scib: m.zero_shot.scib.overall_scib,
    ft_scib: m.finetuned.scib.overall_scib,
    dscib: m.comparison.delta_overall_scib * 100,
    total_p: fmtParams(m.cost.total_params),
    train_p: `${fmtParams(m.cost.trainable_params)} (%${m.cost.trainable_pct})`,
    ft_sec: fmtTime(m.cost.total_train_seconds),
    zs_sec: fmtTime(m.cost.zs_extract_seconds),
    vram: `${m.cost.peak_vram_mb} MB`,
  }));
  const signR = (v) => v == null ? "–" : `${v >= 0 ? "+" : ""}${fmt.f2(v)}`;
  host.append(card(
    "Temsil Uzayı Kalitesi (scIB Öncesi/Sonrası) ve Mühendislik Maliyeti",
    "Her fold'un test hücrelerinden alınan fine-tuned sondan bir önceki katman (penultimate) embedding'lerinin scIB metrikleri ve RTX 4060 eğitim maliyetleri.",
    dataTable([
      { key: "model", label: "Model" },
      { key: "zs_bio", label: "ZS Bio", num: true, fmt: fmt.f4 },
      { key: "ft_bio", label: "FT Bio", num: true, fmt: fmt.f4, best: "max" },
      { key: "dbio", label: "Δ Bio (p)", num: true, render: signR },
      { key: "zs_batch", label: "ZS Batch", num: true, fmt: fmt.f4 },
      { key: "ft_batch", label: "FT Batch", num: true, fmt: fmt.f4 },
      { key: "dbatch", label: "Δ Batch (p)", num: true, render: signR },
      { key: "zs_scib", label: "ZS scIB", num: true, fmt: fmt.f4 },
      { key: "ft_scib", label: "FT scIB", num: true, fmt: fmt.f4, best: "max" },
      { key: "dscib", label: "Δ scIB (p)", num: true, render: signR },
      { key: "total_p", label: "Toplam Param." },
      { key: "train_p", label: "Eğitilebilir" },
      { key: "ft_sec", label: "FT Süresi" },
      { key: "zs_sec", label: "ZS Süresi" },
      { key: "vram", label: "Peak VRAM" },
    ], scibRows, { filename: `ft_scib_maliyet_${ds.dataset}.csv` }),
  ));
}
