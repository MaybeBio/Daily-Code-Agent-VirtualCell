// Page 12 — Systematic Harmony Batch-Correction Impact (Before vs. After across all representations).
import { api } from "../api.js";
import { barChart, destroyAllCharts, labelledScatter, seriesColor } from "../charts.js";
import { isReady, navigate, refreshMeta, state } from "../state.js";
import { card, checkboxGroup, clear, dataTable, el, fmt, jobPanel, kindBadge, kindColor, methodPicker, notice, seg, select, toast } from "../ui.js";
import { tile } from "./classification.js";

const destroyIn = (node) => node.querySelectorAll("canvas").forEach((c) => Chart.getChart(c)?.destroy());

const COMPARE_METRICS = [
  { value: "best_macro_f1", label: "Makro F1" },
  { value: "best_auc", label: "ROC-AUC" },
  { value: "overall_scib", label: "scIB Overall" },
  { value: "avg_bio", label: "AvgBIO" },
  { value: "avg_batch", label: "AvgBatch" },
];

const DELTA_METRICS = [
  { value: "delta_best_macro_f1", label: "Δ Makro F1" },
  { value: "delta_best_auc", label: "Δ ROC-AUC" },
  { value: "delta_overall_scib", label: "Δ scIB Overall" },
];

function fmtSignedPts(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  const pts = v * 100;
  return `${pts >= 0 ? "+" : ""}${fmt.f2(pts)}`;
}

export function renderHarmony(view) {
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "13. Harmony Batch Düzeltme Etkisi (Öncesi vs. Sonrası)"),
    el("p", {}, "Tüm taban ve temel model temsillerine ayrı ayrı Harmony uygulayarak batch düzeltmesinin denetimli (Makro F1, ROC-AUC) ve etiketsiz (scIB AvgBIO / AvgBatch) başarım üzerindeki net etkisini karşılaştırır."))));

  view.append(notice("info",
    "Bilimsel not: Harmony hücre tipi etiketlerine bakmaz ancak tüm donör/batch hücrelerini birlikte hizaladığı (transductive) için katı sızıntısız LOGO kıyaslamasından (Sayfa 3 & 8) ayrı olarak bu sayfada raporlanır."));

  const isCustomActive = isReady() && state.meta && !state.meta.id.startsWith("builtin_");
  let mode = isCustomActive ? "live" : "precomputed";
  const modeHost = el("div", { class: "mt" });
  const modeSwitch = seg([
    { value: "precomputed", label: "Hazır 5 Veri Seti (Ön-Hesaplı)" },
    { value: "live", label: "Canlı Çalıştırma (Aktif Veri Seti)" },
  ], mode, (v) => {
    mode = v;
    renderMode();
  });
  view.append(el("div", { class: "mb" }, modeSwitch), modeHost);

  function renderMode() {
    destroyAllCharts();
    clear(modeHost);
    if (mode === "precomputed") buildPrecomputedView(modeHost);
    else buildLiveView(modeHost);
  }
  renderMode();
}

// =====================================================================
// Mode A: Precomputed 5 Multi-Batch Benchmark Datasets (Instant)
// =====================================================================
function buildPrecomputedView(host) {
  host.append(el("div", { class: "muted" }, "Hazır Harmony sonuçları yükleniyor…"));
  api.harmonyBuiltins().then((res) => {
    clear(host);
    const list = res.datasets || [];
    if (!list.length) {
      host.append(notice("warn", "Hazır Harmony sonuç dosyası bulunamadı. 'Canlı Çalıştırma' sekmesini kullanabilirsiniz."));
      return;
    }
    const activeKey = state.dsId && state.dsId.startsWith("builtin_") ? state.dsId.replace("builtin_", "") : null;
    let selected = list.some((d) => d.key === activeKey) ? activeKey : list[0].key;
    const body = el("div", { class: "mt" });
    const bar = el("div", { class: "row between mb" },
      el("div", { class: "row" },
        el("span", { class: "muted small" }, "Veri seti:"),
        seg(list.map((d) => ({ value: d.key, label: d.label })), selected, (v) => { selected = v; load(); })),
      el("span", { class: "muted small" }, "PBMC 68k tek donörlü olduğu için çok-batch'li 5 veri seti gösterilir."));
    host.append(bar, body);

    async function load() {
      destroyAllCharts();
      clear(body).append(el("div", { class: "muted" }, "Yükleniyor…"));
      try {
        const d = await api.harmonyBuiltin(selected);
        clear(body);
        renderHarmonyDashboard(body, d);
      } catch (e) {
        clear(body).append(notice("bad", `Sonuç yüklenemedi: ${e.message}`));
      }
    }
    load();
  }).catch((e) => {
    clear(host).append(notice("bad", `Hazır liste alınamadı: ${e.message}`));
  });
}

// =====================================================================
// Mode B: Live Execution on Active Dataset (Custom or Selected Subset)
// =====================================================================
function buildLiveView(host) {
  if (!isReady()) {
    host.append(card(null, null, el("div", { class: "empty" },
      el("div", { class: "big" }, "Canlı çalıştırma için önce bir veri seti seçin ve ön hazırlığı tamamlayın."),
      el("div", { class: "btn-row", style: { justifyContent: "center", marginTop: "12px" } },
        el("button", { class: "btn primary", onclick: () => navigate(state.meta ? "prep" : "data") }, state.meta ? "Ön hazırlığa git" : "Veri yükle")))));
    return;
  }
  const meta = state.meta;
  const pseudoBatch = Boolean(meta.prep?.summary?.pseudo_batch);
  if (pseudoBatch) {
    host.append(notice("warn", "Aktif veri setinde gerçek bir batch/donör sütunu seçilmediği için Harmony uygulanamaz. Çok-batch'li bir veri seti seçin veya 'Hazır 5 Veri Seti' sekmesini inceleyin."));
    return;
  }

  const reps = meta.representations;
  const initial = Object.keys(reps).filter((n) => reps[n].supervised_ok !== false && !/scBERT \(mean all\)|scBERT \(max\)/.test(n));
  const picker = methodPicker(reps, { supervised: true, initial });
  const incRaw = el("input", { type: "checkbox", checked: true });
  const clfs = checkboxGroup(state.system.classifiers.map((c) => ({ value: c, label: c })), state.system.classifiers);
  const runBtn = el("button", { class: "btn primary", type: "button", style: { width: "100%", marginTop: "14px" } }, "▶ Harmony Etkisini Hesapla");

  const formCard = card("Ayarlar", "Seçili her temsile ayrı ayrı Harmony uygulanır",
    el("h4", { class: "mb" }, "Temsiller"), picker,
    el("label", { class: "check mt" }, incRaw, "Ham sayım matrisini (Raw Counts) dahil et"),
    el("h4", { class: "mb mt" }, "Sınıflandırıcılar"), clfs,
    runBtn,
    el("div", { class: "explain mt" }, "64 boyuttan büyük temsillerde Harmony öncesinde otomatik 50D PCA/SVD projeksiyonu uygulanır (Korsunsky et al., 2019)."));

  const jobArea = el("div");
  const historySel = el("select", { class: "history-select" });
  const delBtn = el("button", { class: "btn small danger", type: "button" }, "Sil");
  const resultArea = el("div");
  const right = el("div", {},
    jobArea,
    el("div", { class: "row between mb" },
      el("div", { class: "row" }, el("span", { class: "muted small" }, "Sonuç:"), historySel, delBtn),
      el("span", { class: "muted small", id: "harm-stamp" })),
    resultArea);

  host.append(el("div", { class: "grid side" }, formCard, right));

  let currentRid = null;
  async function loadHistory(selectId) {
    const list = await api.results(meta.id, "harmony_impact");
    clear(historySel);
    if (!list.length) {
      historySel.append(el("option", { value: "" }, "Henüz canlı sonuç yok"));
      historySel.disabled = true; delBtn.disabled = true;
      clear(resultArea).append(card(null, null, el("div", { class: "empty" },
        el("div", { class: "big" }, "Henüz bu veri setinde canlı Harmony analizi çalıştırılmadı"),
        el("div", {}, "Soldan modelleri seçip 'Harmony Etkisini Hesapla' düğmesine basın veya üstten 'Hazır 5 Veri Seti' sekmesine geçin."))));
      return;
    }
    historySel.disabled = false; delBtn.disabled = false;
    for (const r of list) historySel.append(el("option", { value: r.id }, `${fmt.date(r.created)} — ${r.title}`));
    const target = selectId && list.some((r) => r.id === selectId) ? selectId : list[0].id;
    historySel.value = target;
    await showResult(target);
  }

  async function showResult(rid) {
    currentRid = rid;
    destroyAllCharts();
    clear(resultArea).append(el("div", { class: "muted" }, "Yükleniyor…"));
    try {
      const res = await api.result(meta.id, rid);
      if (currentRid !== rid) return;
      clear(resultArea);
      const st = document.getElementById("harm-stamp");
      if (st) st.textContent = `Kaydedildi: ${fmt.date(res.created)}`;
      renderHarmonyDashboard(resultArea, res.data);
    } catch (e) {
      clear(resultArea).append(notice("bad", `Sonuç açılamadı: ${e.message}`));
    }
  }

  historySel.addEventListener("change", () => showResult(historySel.value));
  delBtn.addEventListener("click", async () => {
    if (!currentRid || !confirm("Bu sonuç silinsin mi?")) return;
    await api.deleteResult(meta.id, currentRid);
    toast("Sonuç silindi");
    loadHistory();
  });

  function attach(job) {
    state.jobs.harmony_impact = job;
    runBtn.disabled = true;
    clear(jobArea).append(jobPanel(job, {
      onDone: async (j) => {
        delete state.jobs.harmony_impact;
        runBtn.disabled = false;
        if (state.tab !== "harmony_impact") return;
        toast("Harmony etki analizi tamamlandı");
        await refreshMeta();
        if (j.result?.result_id) await loadHistory(j.result.result_id);
      },
      onError: (e) => {
        delete state.jobs.harmony_impact;
        runBtn.disabled = false;
        if (state.tab === "harmony_impact" && e.job?.status === "error") toast(`Hata: ${e.message}`, true);
      },
    }));
  }

  runBtn.addEventListener("click", async () => {
    const methods = picker.getSelected();
    const selClfs = clfs.getSelected();
    if (!methods.length && !incRaw.checked) { toast("En az bir temsil seçin", true); return; }
    if (!selClfs.length) { toast("En az bir sınıflandırıcı seçin", true); return; }
    try {
      const job = await api.analysis(meta.id, "harmony_impact", {
        methods,
        include_raw: incRaw.checked,
        classifiers: selClfs,
      });
      attach(job);
    } catch (e) { toast(e.message, true); }
  });

  const running = state.jobs.harmony_impact;
  if (running && running.dataset_id === meta.id) attach(running);
  const pending = state.pendingResult && state.pendingResult.analysis === "harmony_impact" ? state.pendingResult.id : null;
  state.pendingResult = null;
  loadHistory(pending);
}

// =====================================================================
// Shared Rich Dashboard (Precomputed & Live)
// =====================================================================
function renderHarmonyDashboard(container, d) {
  const rows = (d.rows || []).filter((r) => !/scBERT \(mean all\)|scBERT \(max\)/.test(r.method));
  if (!rows.length) {
    container.append(notice("warn", "Gösterilecek sonuç satırı yok."));
    return;
  }

  const meanDeltaScib = rows.reduce((s, r) => s + (r.delta_overall_scib || 0), 0) / rows.length;
  const meanDeltaF1 = rows.reduce((s, r) => s + (r.delta_best_macro_f1 || 0), 0) / rows.length;
  const bestScibGain = [...rows].sort((a, b) => (b.delta_overall_scib || -9) - (a.delta_overall_scib || -9))[0];
  const scibImproved = rows.filter((r) => (r.delta_overall_scib || 0) > 0).length;
  const f1Improved = rows.filter((r) => (r.delta_best_macro_f1 || 0) > 0).length;

  // ---- KPI Tiles
  container.append(el("div", { class: "tiles" },
    tile("Ort. Δ scIB Overall", `${fmtSignedPts(meanDeltaScib)} puan`, `${scibImproved}/${rows.length} modelde artış`),
    tile("Ort. Δ Makro F1", `${fmtSignedPts(meanDeltaF1)} puan`, `${f1Improved}/${rows.length} modelde artış`),
    tile("En yüksek scIB kazancı", bestScibGain.method, `${fmtSignedPts(bestScibGain.delta_overall_scib)} puan (${fmt.f4(bestScibGain.overall_scib_before)} → ${fmt.f4(bestScibGain.overall_scib_after)})`),
    tile("Kapsam", `${rows.length} temsil`, `${d.n_batches ?? "–"} batch · ${fmt.int(d.n_cells)} hücre`)));

  // ---- Chart 1: Before vs After Grouped Horizontal Bar
  let cmpMetric = "overall_scib";
  const c1 = card("Harmony Öncesi vs. Sonrası Karşılaştırması", "Mavi = Harmony öncesi (orijinal), Turuncu = Harmony sonrası.");
  const c1Host = el("div");
  c1.querySelector(".card-head").append(seg(COMPARE_METRICS, cmpMetric, (v) => { cmpMetric = v; drawCompare(); }));
  c1.append(c1Host);
  const drawCompare = () => {
    destroyIn(c1Host); clear(c1Host);
    const bKey = `${cmpMetric}_before`;
    const aKey = `${cmpMetric}_after`;
    const sorted = [...rows].sort((a, b) => (b[aKey] ?? -1) - (a[aKey] ?? -1));
    barChart(c1Host, {
      labels: sorted.map((r) => r.method),
      series: [
        { label: "Harmony Öncesi", data: sorted.map((r) => r[bKey]), color: seriesColor(0) },
        { label: "Harmony Sonrası", data: sorted.map((r) => r[aKey]), color: seriesColor(1) },
      ],
      horizontal: true, min: 0, max: 1, height: sorted.length > 7 ? "tall" : "",
    });
  };
  drawCompare();

  // ---- Chart 2: Net Impact (Delta = After - Before) Bar Chart
  let deltaMetric = "delta_best_macro_f1";
  const c2 = card("Net Etki (Δ = Sonra − Önce, Puan)", "Yeşil = Harmony kazanç sağladı, Kırmızı = performans düştü (aşırı düzeltme riski).");
  const c2Host = el("div");
  c2.querySelector(".card-head").append(seg(DELTA_METRICS, deltaMetric, (v) => { deltaMetric = v; drawDelta(); }));
  c2.append(c2Host);
  const drawDelta = () => {
    destroyIn(c2Host); clear(c2Host);
    const sorted = [...rows].sort((a, b) => (b[deltaMetric] ?? -9) - (a[deltaMetric] ?? -9));
    const vals = sorted.map((r) => r[deltaMetric] != null ? Number((r[deltaMetric] * 100).toFixed(2)) : 0);
    const bound = Math.max(2, Math.ceil(Math.max(...vals.map((x) => Math.abs(x))) * 1.2));
    barChart(c2Host, {
      labels: sorted.map((r) => r.method),
      series: [{
        label: "Değişim (puan)",
        data: vals,
        colors: vals.map((v) => v >= 0 ? seriesColor(2) : seriesColor(7)),
      }],
      horizontal: true, min: -bound, max: bound, digits: 2, legend: false, height: sorted.length > 7 ? "tall" : "",
    });
  };
  drawDelta();
  container.append(el("div", { class: "grid cols-2" }, c1, c2));

  // ---- Chart 3: Trade-off Scatter (Δ AvgBatch vs Δ AvgBIO)
  const scCard = card(
    "Harmony Sonrası Değişim Dengesi: Batch Karışımı (Δ AvgBatch) vs. Biyolojik Koruma (Δ AvgBIO)",
    "Her nokta Harmony uygulandıktan sonraki net değişimi (Sonra − Önce, puan) gösterir. Sağ üst (+, +): ikisi de iyileşti (en ideal) · Sağ alt (+, −): batch karıştı ama hücre tipleri bulanıklaştı (aşırı düzeltme) · Sol alt (−, −): ikisi de geriledi.",
  );
  const pts = rows.map((r) => ({
    x: Number(((r.delta_avg_batch || 0) * 100).toFixed(2)),
    y: Number(((r.delta_avg_bio || 0) * 100).toFixed(2)),
    label: r.method,
    color: kindColor(r.kind),
  }));
  labelledScatter(scCard, {
    points: pts,
    xTitle: "Harmony Sonrası Batch Karışımı Değişimi — Δ AvgBatch (puan, > 0 iyileşme)",
    yTitle: "Harmony Sonrası Biyolojik Koruma Değişimi — Δ AvgBIO (puan, > 0 iyileşme)",
  });
  container.append(scCard);

  // ---- Detailed Comparison Table
  const tableRows = rows.map((r) => ({
    ...r,
    df1_pts: r.delta_best_macro_f1 != null ? r.delta_best_macro_f1 * 100 : null,
    dauc_pts: r.delta_best_auc != null ? r.delta_best_auc * 100 : null,
    dbio_pts: r.delta_avg_bio != null ? r.delta_avg_bio * 100 : null,
    dbatch_pts: r.delta_avg_batch != null ? r.delta_avg_batch * 100 : null,
    dscib_pts: r.delta_overall_scib != null ? r.delta_overall_scib * 100 : null,
  }));
  const signRender = (v) => v == null ? "–" : `${v >= 0 ? "+" : ""}${fmt.f2(v)}`;
  container.append(card("Detaylı Harmony Öncesi / Sonrası Tablosu", "Tüm değişim (Δ) sütunları yüzde puan cinsindendir.", dataTable([
    { key: "method", label: "Temsil" },
    { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
    { key: "best_macro_f1_before", label: "F1 Önce", num: true, fmt: fmt.f4 },
    { key: "best_macro_f1_after", label: "F1 Sonra", num: true, fmt: fmt.f4, best: "max" },
    { key: "df1_pts", label: "Δ F1 (p)", num: true, render: signRender, best: "max" },
    { key: "best_auc_after", label: "AUC Sonra", num: true, fmt: fmt.f4, best: "max" },
    { key: "dauc_pts", label: "Δ AUC (p)", num: true, render: signRender },
    { key: "overall_scib_before", label: "scIB Önce", num: true, fmt: fmt.f4 },
    { key: "overall_scib_after", label: "scIB Sonra", num: true, fmt: fmt.f4, best: "max" },
    { key: "dscib_pts", label: "Δ scIB (p)", num: true, render: signRender, best: "max" },
    { key: "dbio_pts", label: "Δ Bio (p)", num: true, render: signRender },
    { key: "dbatch_pts", label: "Δ Batch (p)", num: true, render: signRender },
  ], tableRows, { sortKey: "dscib_pts", filename: `harmony_etkisi_${d.dataset_key || "canli"}.csv` })));
}
