// Tab — supervised classification with Leave-One-Group-Out CV (evaluate_benchmark.py).
import { analysisPage } from "../analysis.js";
import { barChart } from "../charts.js";
import { state } from "../state.js";
import { card, checkboxGroup, clear, dataTable, el, fmt, kindBadge, matrixTable, methodPicker, seg, select } from "../ui.js";

const METRICS = [
  { value: "macro_f1", label: "Makro F1" },
  { value: "roc_auc_macro_ovr", label: "ROC-AUC (Makro)" },
  { value: "accuracy", label: "Doğruluk" },
  { value: "balanced_accuracy", label: "Dengeli doğruluk" },
  { value: "rare_class_mean_f1", label: "Nadir sınıf F1" },
];

export function renderClassification(view) {
  analysisPage(view, {
    key: "classification",
    title: "3. Denetimli Sınıflandırma",
    description: "Her temsil üzerinde dört sınıflandırıcı eğitilir. Her katta bir batch/donör tamamen dışarıda bırakılır (Leave-One-Group-Out); yani model hiç görmediği bir donörün hücre tiplerini tahmin eder.",
    explain: el("div", {},
      el("div", {}, el("b", {}, "Sızıntı yok: "), "SVD, HVG+PCA ve Autoencoder her katta yalnızca eğitim hücrelerine yeniden uydurulur."),
      el("div", { class: "mt" }, el("b", {}, "Neden 4 sınıflandırıcı? "), "Tek sınıflandırıcı sıralamayı çarpıtabilir (ör. Geneformer kNN'de geride, SVM'de önde).")),
    buildForm(container, meta) {
      const reps = meta.representations;
      const initial = Object.keys(reps).filter((n) => reps[n].supervised_ok !== false && !/scBERT \(mean all\)/.test(n));
      const picker = methodPicker(reps, { supervised: true, initial });
      const clfs = checkboxGroup(state.system.classifiers.map((c) => ({ value: c, label: c })), state.system.classifiers);
      container.append(
        el("h4", { class: "mb" }, "Temsiller"), picker,
        el("h4", { class: "mb mt" }, "Sınıflandırıcılar"), clfs,
        el("div", { class: "help mt" }, "kNN-5 (kosinüs), LogReg (L2 lineer probe), SVM-RBF, MLP (256→128)."));
      return {
        getParams() {
          const methods = picker.getSelected();
          if (!methods.length) throw new Error("En az bir temsil seçin");
          if (!clfs.getSelected().length) throw new Error("En az bir sınıflandırıcı seçin");
          return { methods, classifiers: clfs.getSelected() };
        },
      };
    },
    renderResult,
  });
}

function renderResult(container, res) {
  const d = res.data;
  const methods = Object.keys(d.methods);
  const clfs = d.classifiers;

  // ---- summary heat table: method × classifier macro F1
  const rows = methods.map((m) => {
    const r = { method: m, kind: d.methods[m].kind, seconds: d.methods[m].eval_seconds };
    let best = null;
    for (const c of clfs) {
      const v = d.methods[m].classifiers[c];
      r[c] = v.macro_f1;
      if (!best || v.macro_f1 > best.v.macro_f1) best = { c, v };
    }
    r.best = best.v.macro_f1; r.best_clf = best.c;
    r.auc = best.v.roc_auc_macro_ovr ?? null;
    r.acc = best.v.accuracy; r.bal = best.v.balanced_accuracy; r.rare = best.v.rare_class_mean_f1;
    return r;
  });
  const cols = [
    { key: "method", label: "Yöntem" },
    { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
    ...clfs.map((c) => ({ key: c, label: c, num: true, heat: "col", best: "max", fmt: fmt.f4 })),
    { key: "best", label: "En iyi", num: true, fmt: fmt.f4, best: "max" },
    { key: "auc", label: "ROC-AUC*", num: true, fmt: fmt.f4, best: "max", title: "En iyi sınıflandırıcıyla Makro OvR ROC-AUC" },
    { key: "best_clf", label: "En iyi sınıflandırıcı" },
    { key: "acc", label: "Doğruluk*", num: true, fmt: fmt.f4, title: "En iyi sınıflandırıcıyla" },
    { key: "bal", label: "Dengeli doğr.*", num: true, fmt: fmt.f4 },
    { key: "rare", label: "Nadir sınıf F1*", num: true, fmt: fmt.f4, title: `En az örnekli sınıflar: ${d.rare_classes.join(", ")}` },
    { key: "seconds", label: "Süre (sn)", num: true, fmt: fmt.f2 },
  ];
  const best = [...rows].sort((a, b) => b.best - a.best)[0];
  container.append(el("div", { class: "tiles" },
    tile("En iyi yöntem", best.method, `${best.best_clf} · Makro F1 ${fmt.f4(best.best)}`),
    tile("Kat şeması", `${d.n_folds} kat`, d.fold_scheme),
    tile("Sınıf sayısı", d.classes.length, `Nadir: ${d.rare_classes.join(", ")}`),
    tile("Karşılaştırılan", `${methods.length} × ${clfs.length}`, "yöntem × sınıflandırıcı")));

  container.append(card("Makro F1 tablosu", "Hücre rengi sütun içinde koyulaştıkça değer yüksek; çerçeveli hücre sütunun en iyisi. * en iyi sınıflandırıcıyla.",
    dataTable(cols, rows, { sortKey: "best", filename: "siniflandirma_ozet.csv" })));

  // ---- grouped bar chart with metric switch
  const chartCard = card("Yöntem × sınıflandırıcı karşılaştırması", null);
  const chartHost = el("div");
  let metric = "macro_f1";
  const draw = () => {
    clear(chartHost);
    const order = [...methods].sort((a, b) => rows.find((r) => r.method === b).best - rows.find((r) => r.method === a).best);
    barChart(chartHost, {
      labels: order,
      series: clfs.map((c) => ({ label: c, data: order.map((m) => d.methods[m].classifiers[c][metric]) })),
      horizontal: true, min: 0, max: 1, title: METRICS.find((x) => x.value === metric).label,
      height: order.length > 6 ? "tall" : "",
    });
  };
  chartCard.querySelector(".card-head").append(seg(METRICS, metric, (v) => { metric = v; draw(); }));
  chartCard.append(chartHost);
  container.append(chartCard);
  draw();

  // ---- per batch
  const batchCard = card("Donör / batch bazında Makro F1", "Her satır: o batch test edilirken elde edilen skor. Batch'ler arası fark, temsilin donör farklılıklarına ne kadar dayanıklı olduğunu gösterir.");
  const batchHost = el("div");
  let bClf = clfs.includes("LogReg") ? "LogReg" : clfs[0];
  const drawBatch = () => {
    clear(batchHost);
    const batches = Object.keys(d.methods[methods[0]].classifiers[bClf].per_batch_macro_f1);
    const values = methods.map((m) => batches.map((b) => d.methods[m].classifiers[bClf].per_batch_macro_f1[b]));
    batchHost.append(matrixTable(methods, batches, values, { corner: "yöntem \\ batch", fmt: fmt.f4, min: Math.min(...values.flat()), max: 1 }));
  };
  batchCard.querySelector(".card-head").append(seg(clfs.map((c) => ({ value: c, label: c })), bClf, (v) => { bClf = v; drawBatch(); }));
  batchCard.append(batchHost);
  container.append(batchCard);
  drawBatch();

  // ---- detail: per class + confusion
  const detail = card("Ayrıntı: sınıf bazında başarı ve karışıklık matrisi", null);
  const host = el("div");
  let dm = best.method, dc = best.best_clf;
  const selM = select(methods.map((m) => ({ value: m, label: m })), dm, (v) => { dm = v; drawDetail(); });
  const selC = select(clfs.map((c) => ({ value: c, label: c })), dc, (v) => { dc = v; drawDetail(); });
  detail.querySelector(".card-head").append(el("div", { class: "row" }, selM, selC));
  detail.append(host);
  container.append(detail);
  function drawDetail() {
    destroyAllChartsIn(host);
    clear(host);
    const r = d.methods[dm].classifiers[dc];
    const pc = Object.entries(r.per_class).map(([c, v]) => ({ cls: c, ...v }));
    const left = el("div");
    const mid = el("div");
    const right = el("div", { class: "mt" });
    host.append(el("div", { class: "grid cols-2" }, left, mid), right);
    left.append(el("h4", { class: "mb" }, "Sınıf bazında F1"));
    barChart(left, { labels: pc.map((x) => x.cls), series: [{ label: "F1", data: pc.map((x) => x.f1) }], horizontal: true, min: 0, max: 1, title: "F1" });
    mid.append(el("h4", { class: "mb" }, "Sınıf bazında kesinlik / duyarlılık"), dataTable([
      { key: "cls", label: "Sınıf" },
      { key: "precision", label: "Kesinlik", num: true, fmt: fmt.f4 },
      { key: "recall", label: "Duyarlılık", num: true, fmt: fmt.f4 },
      { key: "f1", label: "F1", num: true, fmt: fmt.f4, heat: { min: 0, max: 1 } },
      { key: "support", label: "Hücre", num: true },
    ], pc, { sortKey: "f1", filename: `sinif_f1_${dm}_${dc}.csv` }));
    const cm = r.confusion;
    const norm = cm.map((row) => { const s = row.reduce((a, b) => a + b, 0) || 1; return row.map((v) => v / s); });
    right.append(el("h4", { class: "mb" }, "Karışıklık matrisi (satır = gerçek, sütun = tahmin)"),
      matrixTable(d.classes, d.classes, norm, {
        corner: "gerçek \\ tahmin", min: 0, max: 1, diagonal: true,
        display: (i, j) => cm[i][j], fmt: (v) => fmt.int(v),
        title: (i, j) => `${d.classes[i]} → ${d.classes[j]}: ${cm[i][j]} hücre (%${Math.round(norm[i][j] * 100)})`,
      }),
      el("div", { class: "help mt" }, "Renk satır içi oranı, sayı hücre adedini gösterir. Köşegen dışındaki koyu hücreler en sık karışan sınıf çiftleridir."));
  }
  drawDetail();
}

function destroyAllChartsIn(node) {
  node.querySelectorAll("canvas").forEach((c) => { const ch = Chart.getChart(c); if (ch) ch.destroy(); });
}

function tile(label, value, hint) {
  return el("div", { class: "tile" }, el("div", { class: "label" }, label), el("div", { class: "value", style: { fontSize: "17px" } }, value), hint ? el("div", { class: "hint" }, hint) : null);
}
export { tile };
