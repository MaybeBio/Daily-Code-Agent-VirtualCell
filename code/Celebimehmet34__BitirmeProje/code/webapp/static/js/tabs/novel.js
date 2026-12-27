// Tabs — the project's original analyses (run_novel_analyses.py, analyze_bio_and_costs.py):
// representation fusion, low-data stress test, cross-condition shift, biological error analysis.
import { analysisPage } from "../analysis.js";
import { api } from "../api.js";
import { barChart, lineChart, seriesColor } from "../charts.js";
import { state } from "../state.js";
import { card, checkboxGroup, clear, dataTable, el, fmt, kindBadge, matrixTable, methodPicker, notice, seg, select, toast } from "../ui.js";
import { tile } from "./classification.js";

const supervisedReps = (reps) => Object.keys(reps).filter((n) => reps[n].supervised_ok !== false);
const destroyIn = (node) => node.querySelectorAll("canvas").forEach((c) => Chart.getChart(c)?.destroy());

// =====================================================================
// Fusion (Page 7)
// =====================================================================
const TYPE_LABEL = {
  single: "Tekil",
  concat: "Concat + LogReg",
  late: "Olasılık Ortalaması",
  equal: "Eşit Ağırlıklı (1/M)",
  weighted: "Öğrenilebilir Ağırlıklı",
};
const TYPE_SLOT = { single: 0, concat: 1, late: 3, equal: 4, weighted: 2 };

const FUSION_STRATEGIES = [
  {
    value: "concat",
    label: "1. Concat + LogReg (Erken Birleştirme)",
    desc: "L2-normalize edilen embedding'leri uç uca ekler, ardından LOGO katlarında LogReg eğitir.",
  },
  {
    value: "late",
    label: "2. Olasılık Ortalaması (Late Fusion)",
    desc: "Her temsil kendi LogReg olasılıklarını üretir; sınıf olasılıkları ortalanarak karar verilir.",
  },
  {
    value: "equal",
    label: "3. Eşit Ağırlıklı Füzyon (1/M — Ablasyon)",
    desc: "Ortak projeksiyon katmanlarını sabit eşit 1/M ağırlıkla toplar; öğrenilen ağırlığın gerçek katkısını ölçer.",
  },
  {
    value: "weighted",
    label: "4. Öğrenilebilir Ağırlıklı Füzyon",
    desc: "Ortak boyuta yansıtılan temsilleri geri yayılımla öğrenilen softmax ağırlıklarıyla birleştirir.",
  },
];

const FUSION_METRICS = [
  { value: "macro_f1", label: "Makro F1" },
  { value: "roc_auc_macro_ovr", label: "ROC-AUC (Makro)" },
  { value: "accuracy", label: "Doğruluk" },
  { value: "balanced_accuracy", label: "Dengeli doğr." },
];

export function renderFusion(view) {
  analysisPage(view, {
    key: "fusion",
    title: "8. Temsil Füzyonu",
    description: "Birden çok temsili dört farklı stratejiyle birleştirerek tekil modellerin üzerine çıkılıp çıkılamadığını sızıntısız LOGO çapraz doğrulama ile test eder.",
    explain: el("div", {},
      el("div", {}, el("b", {}, "4 Strateji: "), "Erken birleştirme (Concat), geç birleştirme (Olasılık Ortalaması), sabit eşit ağırlıklı projeksiyon (1/M ablasyonu) ve öğrenilebilir softmax ağırlıklı füzyon aynı katlarda kıyaslanır."),
      el("div", { class: "mt" }, el("b", {}, "CKA Önerileri: "), "Sayfa 7'deki (Temsil Uzayı Benzerliği) düşük CKA + yüksek F1 çiftleri doğrudan tek tıkla seçilebilir."),
      el("div", { class: "mt" }, "Autoencoder seçilirse her katta yalnızca eğitim hücreleriyle kat-dışı (out-of-fold) hesaplanır.")),
    buildForm(container, meta) {
      const reps = meta.representations;
      const fms = Object.keys(reps).filter((n) => reps[n].kind === "foundation" && !/scBERT/.test(n));
      const picker = methodPicker(reps, { supervised: true, initial: fms.length >= 2 ? fms.slice(0, 3) : supervisedReps(reps).slice(0, 3) });

      // CKA-informed compact quick-pick suggestions
      const suggHost = el("div", { class: "mb" });
      api.fusionSuggestions(meta.id).then((res) => {
        if (!res.suggestions || !res.suggestions.length) return;
        const list = el("div", { class: "sugg-list" }, res.suggestions.map((s) =>
          el("div", { class: "sugg-item" },
            el("div", { style: { minWidth: 0 } },
              el("div", { class: "st" }, s.title, " ", el("span", { class: "badge info", style: { marginLeft: "4px" } }, s.badge)),
              el("div", { class: "sh" }, s.hint)),
            el("button", {
              class: "btn small",
              type: "button",
              onclick: () => {
                picker.setSelected(s.models);
                toast(`Seçildi: ${s.models.join(" + ")}`);
              },
            }, "Seç"))));
        clear(suggHost).append(
          el("h4", { class: "mb" }, "Hızlı Model Seçimi (Önerilen Gruplar)"),
          el("div", { class: "help mb" }, res.has_cka
            ? "Sayfa 7'deki temsil benzerliği (CKA) analizine göre birbirini tamamlayan çiftler ve sık kullanılan model grupları. 'Seç'e basınca alttaki listede işaretlenir."
            : "Sık kullanılan model kombinasyonları. 'Seç'e basınca alttaki listede işaretlenir."),
          list);
      }).catch(() => { /* ignore */ });

      // Explicit 4-strategy selector with clear descriptions
      const selectedStrats = new Set(["concat", "late", "equal", "weighted"]);
      const stratList = el("div", { class: "strat-list" }, FUSION_STRATEGIES.map((st) => {
        const inp = el("input", { type: "checkbox", checked: selectedStrats.has(st.value) });
        inp.addEventListener("change", () => {
          if (inp.checked) selectedStrats.add(st.value);
          else selectedStrats.delete(st.value);
        });
        return el("label", { class: "strat-item" },
          inp,
          el("div", {}, el("div", { class: "sn" }, st.label), el("div", { class: "sd" }, st.desc)));
      }));

      const singles = el("input", { type: "checkbox", checked: true });
      const epochs = el("input", { type: "number", value: 45, min: 5, max: 150 });
      const proj = el("input", { type: "number", value: 128, min: 16, max: 512 });
      const nSeeds = el("input", { type: "number", value: 1, min: 1, max: 5 });

      container.append(
        suggHost,
        el("h4", { class: "mb" }, "Birleştirilecek temsiller (en az 2)"), picker,
        el("h4", { class: "mb mt" }, "Füzyon yöntemleri (4 strateji)"), stratList,
        el("label", { class: "check mt" }, singles, "Karşılaştırma için her temsili tek başına da değerlendir"),
        el("div", { class: "field-row mt" },
          el("label", { class: "field" }, "Epoch", epochs),
          el("label", { class: "field" }, "Ortak boyut", proj),
          el("label", { class: "field" }, "Tohum sayısı", nSeeds)),
        el("div", { class: "help" }, "Epoch, ortak boyut ve tohum sayısı projeksiyon tabanlı (Eşit & Öğrenilebilir Ağırlıklı) füzyon için geçerlidir."));
      return {
        getParams() {
          const components = picker.getSelected();
          if (components.length < 2) throw new Error("Füzyon için en az 2 temsil seçin");
          const strategies = FUSION_STRATEGIES.map((s) => s.value).filter((v) => selectedStrats.has(v));
          if (!strategies.length) throw new Error("En az bir füzyon yöntemi seçin");
          return {
            components,
            strategies,
            include_singles: singles.checked,
            epochs: Number(epochs.value) || 45,
            proj_dim: Number(proj.value) || 128,
            n_seeds: Number(nSeeds.value) || 1,
          };
        },
      };
    },
    renderResult(container, res) {
      const d = res.data;
      const rows = d.rows.map((r) => ({ ...r, type_label: TYPE_LABEL[r.type] || r.type }));
      const singles = rows.filter((r) => r.type === "single");
      const fused = rows.filter((r) => r.type !== "single");
      const bestSingle = singles.length ? singles.reduce((a, b) => (b.macro_f1 > a.macro_f1 ? b : a)) : null;
      const bestFused = fused.length ? fused.reduce((a, b) => (b.macro_f1 > a.macro_f1 ? b : a)) : null;
      const gain = bestSingle && bestFused ? bestFused.macro_f1 - bestSingle.macro_f1 : null;
      const aucRows = rows.filter((r) => typeof r.roc_auc_macro_ovr === "number");
      const bestAuc = aucRows.length ? aucRows.reduce((a, b) => (b.roc_auc_macro_ovr > a.roc_auc_macro_ovr ? b : a)) : null;

      // ---- KPI Tiles
      container.append(el("div", { class: "tiles" },
        bestSingle ? tile("En iyi tekil", bestSingle.name, `Makro F1 ${fmt.f4(bestSingle.macro_f1)}`) : null,
        bestFused ? tile("En iyi füzyon", TYPE_LABEL[bestFused.type] || bestFused.name, `Makro F1 ${fmt.f4(bestFused.macro_f1)}`) : null,
        gain != null ? tile("Füzyon kazancı", `${gain >= 0 ? "+" : ""}${fmt.f2(gain * 100)} puan`, gain >= 0 ? "en iyi tekil modele göre" : "füzyon tekil modeli geçemedi") : null,
        bestAuc ? tile("En yüksek ROC-AUC", fmt.f4(bestAuc.roc_auc_macro_ovr), bestAuc.type === "single" ? bestAuc.name : TYPE_LABEL[bestAuc.type]) : null));

      // ---- Row 1: Metric-switchable Strategy Comparison + Learned vs Equal Weights
      const availMetrics = FUSION_METRICS.filter((m) => rows.some((r) => typeof r[m.value] === "number"));
      let activeMetric = "macro_f1";
      const c1 = card("Strateji ve Tekil Model Karşılaştırması", "Renk = strateji türü");
      const c1Host = el("div");
      const lg = el("div", { class: "legend" }, Object.entries(TYPE_LABEL).filter(([k]) => rows.some((r) => r.type === k)).map(([k, l]) =>
        el("span", {}, el("span", { class: "sw", style: { background: seriesColor(TYPE_SLOT[k]) } }), l)));
      if (availMetrics.length > 1) {
        c1.querySelector(".card-head").append(seg(availMetrics, activeMetric, (v) => { activeMetric = v; drawMain(); }));
      }
      c1.append(lg, c1Host);
      const drawMain = () => {
        destroyIn(c1Host); clear(c1Host);
        const valid = rows.filter((r) => typeof r[activeMetric] === "number");
        const sorted = [...valid].sort((a, b) => b[activeMetric] - a[activeMetric]);
        const minV = Math.min(...sorted.map((r) => r[activeMetric]));
        barChart(c1Host, {
          labels: sorted.map((r) => r.type === "single" ? r.name : TYPE_LABEL[r.type]),
          series: [{ label: FUSION_METRICS.find((m) => m.value === activeMetric).label, data: sorted.map((r) => r[activeMetric]), colors: sorted.map((r) => seriesColor(TYPE_SLOT[r.type])) }],
          horizontal: true, min: Math.max(0, Math.floor((minV - 0.05) * 10) / 10), max: 1, legend: false,
        });
      };
      drawMain();

      const weighted = rows.find((r) => r.type === "weighted");
      const c2 = card("Öğrenilen Ağırlıklar vs. Eşit Ağırlık (1/M)", "Öğrenilebilir füzyonun katlar ortalaması softmax ağırlığı (toplam = 1) ile sabit eşit ağırlık kıyası");
      if (weighted?.weights) {
        const ws = Object.entries(weighted.weights).sort((a, b) => b[1] - a[1]);
        const eqVal = 1 / ws.length;
        barChart(c2, {
          labels: ws.map((w) => w[0]),
          series: [
            { label: "Öğrenilen ağırlık", data: ws.map((w) => w[1]), color: seriesColor(TYPE_SLOT.weighted) },
            { label: `Eşit ağırlık (1/${ws.length})`, data: ws.map(() => Number(eqVal.toFixed(4))), color: seriesColor(TYPE_SLOT.equal) },
          ],
          horizontal: true, min: 0, max: Math.min(1, Math.max(0.5, ...ws.map((w) => w[1] + 0.08))),
        });
        if (weighted.weight_std) {
          c2.append(el("div", { class: "help mt" }, "Katlar arası standart sapma: " + ws.map(([k]) => `${k} ±${fmt.f4(weighted.weight_std[k])}`).join(" · ")));
        }
      } else {
        c2.append(el("div", { class: "empty" }, "Öğrenilebilir ağırlıklı füzyon seçilmedi."));
      }
      container.append(el("div", { class: "grid cols-2" }, c1, c2));

      // ---- Row 2: Fusion Gain (Delta F1) Bar Chart + Per-Class F1 Comparison (Best Fusion vs Best Single)
      const row2Cards = [];
      if (bestSingle && fused.length) {
        const gainCard = card("Füzyon Kazancı (Δ Makro F1, Puan)", `En iyi tekil model (${bestSingle.name}: ${fmt.f4(bestSingle.macro_f1)}) baz alınarak her füzyon yönteminin net kazancı.`);
        const gSorted = [...fused].sort((a, b) => b.macro_f1 - a.macro_f1);
        const deltas = gSorted.map((r) => Number(((r.macro_f1 - bestSingle.macro_f1) * 100).toFixed(2)));
        const bound = Math.max(1, Math.ceil(Math.max(...deltas.map((x) => Math.abs(x))) * 1.25));
        barChart(gainCard, {
          labels: gSorted.map((r) => TYPE_LABEL[r.type] || r.name),
          series: [{
            label: "Δ Makro F1 (puan)",
            data: deltas,
            colors: deltas.map((v) => v >= 0 ? seriesColor(2) : seriesColor(7)),
          }],
          horizontal: true, min: Math.min(0, -bound), max: bound, digits: 2, legend: false,
        });
        row2Cards.push(gainCard);
      }

      if (bestSingle?.per_class_f1 && bestFused?.per_class_f1) {
        const clsList = Object.keys(bestFused.per_class_f1).sort(
          (a, b) => (bestFused.per_class_f1[b] - bestSingle.per_class_f1[b]) - (bestFused.per_class_f1[a] - bestSingle.per_class_f1[a]),
        );
        const clsCard = card(
          "Sınıf Bazında F1: En İyi Füzyon vs. En İyi Tekil",
          `${TYPE_LABEL[bestFused.type]} vs. ${bestSingle.name} — en fazla kazanç sağlayan hücre tipleri üstte sıralıdır.`,
        );
        barChart(clsCard, {
          labels: clsList,
          series: [
            { label: TYPE_LABEL[bestFused.type], data: clsList.map((c) => bestFused.per_class_f1[c]), color: seriesColor(TYPE_SLOT[bestFused.type]) },
            { label: bestSingle.name, data: clsList.map((c) => bestSingle.per_class_f1[c]), color: seriesColor(TYPE_SLOT.single) },
          ],
          horizontal: true, min: 0, max: 1, height: clsList.length > 8 ? "tall" : "",
        });
        row2Cards.push(clsCard);
      }
      if (row2Cards.length === 2) container.append(el("div", { class: "grid cols-2" }, row2Cards[0], row2Cards[1]));
      else if (row2Cards.length === 1) container.append(row2Cards[0]);

      // ---- Row 3: Per-Batch Heatmap across Fusion & Singles
      if (rows.every((r) => r.per_batch_macro_f1 && Object.keys(r.per_batch_macro_f1).length)) {
        const batches = Object.keys(rows[0].per_batch_macro_f1);
        const ordered = [...fused.sort((a, b) => b.macro_f1 - a.macro_f1), ...singles.sort((a, b) => b.macro_f1 - a.macro_f1)];
        const matVals = ordered.map((r) => batches.map((b) => r.per_batch_macro_f1[b]));
        container.append(card(
          "Donör / Batch Bazında Makro F1 Karşılaştırması",
          "Füzyon yöntemlerinin her bir test donörü/teknolojisi üzerinde tekil modellere kıyasla tutarlılığını gösterir.",
          matrixTable(
            ordered.map((r) => r.type === "single" ? r.name : TYPE_LABEL[r.type]),
            batches,
            matVals,
            { corner: "yöntem \\ batch", fmt: fmt.f4, min: Math.min(...matVals.flat()), max: 1 },
          ),
        ));
      }

      // ---- Row 4: Full Results Table (with ROC-AUC & Delta)
      const tableRows = rows.map((r) => ({
        ...r,
        delta_pts: bestSingle && r.type !== "single" ? (r.macro_f1 - bestSingle.macro_f1) * 100 : null,
      }));
      const cols = [
        { key: "name", label: "Strateji / temsil" },
        { key: "type_label", label: "Tür" },
        { key: "dim", label: "Boyut", num: true },
        {
          key: "macro_f1", label: "Makro F1", num: true, heat: "col", best: "max",
          render: (v, r) => r.macro_f1_std != null ? `${fmt.f4(v)} ± ${fmt.f4(r.macro_f1_std)}` : fmt.f4(v),
        },
        ...(availMetrics.some((m) => m.value === "roc_auc_macro_ovr") ? [{ key: "roc_auc_macro_ovr", label: "ROC-AUC", num: true, fmt: fmt.f4, heat: "col", best: "max" }] : []),
        { key: "accuracy", label: "Doğruluk", num: true, fmt: fmt.f4, heat: "col", best: "max" },
        { key: "balanced_accuracy", label: "Dengeli doğr.", num: true, fmt: fmt.f4, heat: "col", best: "max" },
        ...(bestSingle ? [{ key: "delta_pts", label: "Δ F1 (puan)", num: true, render: (v) => v == null ? "–" : `${v >= 0 ? "+" : ""}${fmt.f2(v)}` }] : []),
      ];
      container.append(card("Sonuç Tablosu", null, dataTable(cols, tableRows, { sortKey: "macro_f1", filename: "fuzyon.csv" })));

      // ---- Row 5: Selectable Strategy Confusion Matrix
      if (d.classes && rows.some((r) => r.confusion)) {
        const cmRows = rows.filter((r) => r.confusion);
        let cmSel = (bestFused && bestFused.confusion ? bestFused : cmRows[0]).name;
        const cmCard = card("Karışıklık Matrisi (Strateji Seçimli)", "Satır = gerçek hücre tipi, sütun = tahmin edilen tip.");
        const cmHost = el("div");
        cmCard.querySelector(".card-head").append(select(
          cmRows.map((r) => ({ value: r.name, label: `${r.type === "single" ? r.name : TYPE_LABEL[r.type]} (F1 ${fmt.f4(r.macro_f1)})` })),
          cmSel,
          (v) => { cmSel = v; drawCm(); },
        ));
        cmCard.append(cmHost);
        const drawCm = () => {
          clear(cmHost);
          const rec = cmRows.find((r) => r.name === cmSel);
          const cm = rec.confusion;
          const norm = cm.map((row) => { const s = row.reduce((a, b) => a + b, 0) || 1; return row.map((v) => v / s); });
          cmHost.append(matrixTable(d.classes, d.classes, norm, {
            corner: "gerçek \\ tahmin", min: 0, max: 1, diagonal: true,
            display: (i, j) => cm[i][j], fmt: (v) => fmt.int(v),
            title: (i, j) => `${d.classes[i]} → ${d.classes[j]}: ${cm[i][j]} hücre (%${Math.round(norm[i][j] * 100)})`,
          }));
        };
        drawCm();
        container.append(cmCard);
      }
    },
  });
}

// =====================================================================
// Low-data stress test (Page 8)
// =====================================================================
export function renderLowData(view) {
  analysisPage(view, {
    key: "low_data",
    title: "9. Az Veri Stres Testi",
    description: "Her katta eğitim hücrelerinin yalnızca bir kısmı (sınıf oranları korunarak) kullanılır; test batch'i tam kalır. Etiketli veri az olduğunda hangi temsilin daha dayanıklı olduğunu gösterir.",
    explain: el("div", {}, "Her oran birden çok rastgele tohumla tekrarlanır; grafikte ortalama, tabloda ± standart sapma verilir. Taban yöntemler etiketsiz tüm-veri temsilleriyle girer (projedeki analizle aynı)."),
    buildForm(container, meta) {
      const reps = meta.representations;
      const initial = supervisedReps(reps).filter((n) => /Autoencoder|scGPT|Geneformer|scFoundation|mean detected|HVG/.test(n));
      const picker = methodPicker(reps, { supervised: true, initial });
      const fr = checkboxGroup([0.05, 0.1, 0.25, 0.5, 0.75, 1].map((f) => ({ value: f, label: `%${f * 100}` })), [0.1, 0.25, 0.5, 1]);
      const clfs = checkboxGroup([{ value: "LogReg", label: "LogReg" }, { value: "kNN-5", label: "kNN-5" }], ["LogReg", "kNN-5"]);
      const seeds = el("input", { type: "number", value: 3, min: 1, max: 10 });
      container.append(
        el("h4", { class: "mb" }, "Temsiller"), picker,
        el("h4", { class: "mb mt" }, "Eğitim verisi oranları"), fr,
        el("h4", { class: "mb mt" }, "Sınıflandırıcılar"), clfs,
        el("label", { class: "field mt" }, "Tekrar (tohum) sayısı", seeds));
      return {
        getParams() {
          const methods = picker.getSelected();
          if (!methods.length) throw new Error("En az bir temsil seçin");
          if (!fr.getSelected().length) throw new Error("En az bir oran seçin");
          if (!clfs.getSelected().length) throw new Error("Bir sınıflandırıcı seçin");
          return { methods, fractions: fr.getSelected(), classifiers: clfs.getSelected(), n_seeds: Number(seeds.value) };
        },
      };
    },
    renderResult(container, res) {
      const d = res.data;
      const methods = [...new Set(d.rows.map((r) => r.method))];
      let clf = d.classifiers.includes("LogReg") ? "LogReg" : d.classifiers[0];
      const pre = () => (clf === "LogReg" ? "logreg" : "knn5");
      const c = card("Eğitim verisi oranına göre Makro F1", `Her nokta ${d.seeds.length} tohumun ortalaması. Çizgi eğimi düşükse temsil az veriyle de iyi çalışıyor demektir.`);
      const host = el("div");
      const tableHost = el("div");
      if (d.classifiers.length > 1) c.querySelector(".card-head").append(seg(d.classifiers.map((x) => ({ value: x, label: x })), clf, (v) => { clf = v; draw(); }));
      c.append(host);
      container.append(c, card("Tablo", null, tableHost));
      const draw = () => {
        destroyIn(host); clear(host); clear(tableHost);
        const series = methods.map((m, i) => {
          const rs = d.fractions.map((f) => d.rows.find((r) => r.method === m && r.train_fraction === f));
          return {
            label: m, data: rs.map((r) => r?.[`${pre()}_macro_f1_mean`] ?? null), std: rs.map((r) => r?.[`${pre()}_macro_f1_std`] ?? null),
            color: seriesColor(i), dash: i >= 8 ? [6, 4] : [], pointStyle: ["circle", "rect", "triangle", "rectRot"][Math.floor(i / 8) % 4],
          };
        });
        lineChart(host, { labels: d.fractions.map((f) => `%${Math.round(f * 100)}`), series, title: `Makro F1 (${clf})`, xTitle: "Kullanılan eğitim verisi", height: "tall" });
        const rows = methods.map((m) => {
          const r = { method: m, kind: d.rows.find((x) => x.method === m).kind };
          for (const f of d.fractions) {
            const x = d.rows.find((y) => y.method === m && y.train_fraction === f);
            r[`f${f}`] = x?.[`${pre()}_macro_f1_mean`];
            r[`s${f}`] = x?.[`${pre()}_macro_f1_std`];
          }
          const lo = r[`f${d.fractions[0]}`], hi = r[`f${d.fractions[d.fractions.length - 1]}`];
          r.retained = hi ? lo / hi : null;
          return r;
        });
        tableHost.append(dataTable([
          { key: "method", label: "Yöntem" },
          { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
          ...d.fractions.map((f) => ({ key: `f${f}`, label: `%${Math.round(f * 100)}`, num: true, heat: "col", best: "max", render: (v, r) => `${fmt.f4(v)} ± ${fmt.f4(r[`s${f}`])}` })),
          { key: "retained", label: "Korunan başarı", num: true, fmt: fmt.pct, title: "En düşük oran / en yüksek oran skoru" },
        ], rows, { sortKey: `f${d.fractions[0]}`, filename: `az_veri_${clf}.csv` }));
      };
      draw();
    },
  });
}

// =====================================================================
// Cross-condition generalisation
// =====================================================================
export function renderCondition(view) {
  analysisPage(view, {
    key: "cross_condition",
    title: "10. Koşul Geçişi (Biyolojik Durum Değişimi)",
    description: "Bir koşuldaki hücrelerle eğitip diğer koşuldaki hücrelerin tipini tahmin eder (ör. kontrol → IFN-β uyarılmış). Temsilin biyolojik durum değişimine karşı ne kadar sağlam olduğunu ölçer.",
    explain: el("div", {}, "Taban yöntemler (SVD/PCA/Autoencoder) yalnızca eğitim koşulundaki hücrelere uydurulur."),
    buildForm(container, m) {
      const counts = m.prep?.qc?.condition_counts;
      if (!counts) {
        container.append(notice("warn", "Bu veri setinde koşul sütunu seçilmedi. Veri Yükleme sekmesinde bir koşul sütunu seçip ön hazırlığı yeniden çalıştırın."));
        return { getParams() { throw new Error("Koşul sütunu yok"); } };
      }
      const conds = Object.keys(counts);
      let a = conds[0], b = conds[1] || conds[0];
      const reps = m.representations;
      const picker = methodPicker(reps, { supervised: true, initial: supervisedReps(reps).filter((n) => !/scBERT \(mean all\)|scBERT \(max\)/.test(n)) });
      const both = el("input", { type: "checkbox", checked: true });
      const opts = conds.map((c) => ({ value: c, label: `${c} (${counts[c]} hücre)` }));
      container.append(
        el("div", { class: "field-row" },
          el("label", { class: "field" }, "Eğitim koşulu", select(opts, a, (v) => { a = v; })),
          el("label", { class: "field" }, "Test koşulu", select(opts, b, (v) => { b = v; }))),
        el("label", { class: "check mb" }, both, "Ters yönü de çalıştır"),
        el("h4", { class: "mb mt" }, "Temsiller"), picker);
      return {
        getParams() {
          if (a === b) throw new Error("İki farklı koşul seçin");
          const methods = picker.getSelected();
          if (!methods.length) throw new Error("En az bir temsil seçin");
          return { methods, condition_a: a, condition_b: b, both_directions: both.checked };
        },
      };
    },
    renderResult(container, res) {
      const d = res.data;
      const methods = [...new Set(d.rows.map((r) => r.method))];
      let metric = "logreg_macro_f1";
      const c = card("Koşullar arası genelleme", "Her yön ayrı renk. Yüksek değer = temsil koşul değişiminden az etkileniyor.");
      const host = el("div");
      c.querySelector(".card-head").append(seg([
        { value: "logreg_macro_f1", label: "LogReg F1" }, { value: "knn5_macro_f1", label: "kNN-5 F1" },
        { value: "logreg_acc", label: "LogReg doğruluk" }, { value: "knn5_acc", label: "kNN-5 doğruluk" }], metric, (v) => { metric = v; draw(); }));
      c.append(host);
      const draw = () => {
        destroyIn(host); clear(host);
        const order = [...methods].sort((x, y) => avg(y) - avg(x));
        barChart(host, {
          labels: order,
          series: d.directions.map((dir) => ({ label: dir, data: order.map((m) => d.rows.find((r) => r.method === m && r.direction === dir)?.[metric]) })),
          horizontal: true, min: 0, max: 1, height: order.length > 6 ? "tall" : "",
        });
      };
      const avg = (m) => { const rs = d.rows.filter((r) => r.method === m); return rs.reduce((s, r) => s + r[metric], 0) / rs.length; };
      container.append(c);
      draw();
      container.append(card("Sonuç tablosu", null, dataTable([
        { key: "direction", label: "Yön" },
        { key: "method", label: "Yöntem" },
        { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
        { key: "n_train", label: "Eğitim", num: true },
        { key: "n_test", label: "Test", num: true },
        { key: "logreg_macro_f1", label: "LogReg F1", num: true, fmt: fmt.f4, heat: "col", best: "max" },
        { key: "knn5_macro_f1", label: "kNN-5 F1", num: true, fmt: fmt.f4, heat: "col", best: "max" },
        { key: "logreg_acc", label: "LogReg doğr.", num: true, fmt: fmt.f4 },
        { key: "knn5_acc", label: "kNN-5 doğr.", num: true, fmt: fmt.f4 },
      ], d.rows, { sortKey: "logreg_macro_f1", filename: "kosul_gecisi.csv" })));
      for (const dir of d.directions) {
        const rs = d.rows.filter((r) => r.direction === dir);
        const classes = Object.keys(rs[0].per_class_logreg_f1);
        container.append(card(`Sınıf bazında LogReg F1 — ${dir}`, "Hangi hücre tipleri koşul değişiminden en çok etkileniyor?",
          matrixTable(rs.map((r) => r.method), classes, rs.map((r) => classes.map((c) => r.per_class_logreg_f1[c])), { corner: "yöntem \\ tip", fmt: fmt.f4, min: 0, max: 1 })));
      }
    },
  });
}

// =====================================================================
// Biological error analysis
// =====================================================================
export function renderBio(view) {
  analysisPage(view, {
    key: "bio_errors",
    title: "11. Biyolojik Hata Analizi",
    description: "Seçilen temsil + sınıflandırıcının en sık karıştırdığı hücre tipi çiftlerini bulur ve bu hücrelerde ayırt edici marker genlerin ifadesine bakar. Hatalar biyolojik geçiş bölgesinde mi yoksa rastgele mi?",
    explain: el("div", {}, "Her çift için üç grup karşılaştırılır: ", el("b", {}, "doğru sınıflanan gerçek tip"), ", ", el("b", {}, "yanlış sınıflanan hücreler"), " ve ", el("b", {}, "doğru sınıflanan tahmin edilen tip"),
      ". Yanlış sınıflananların ifadesi iki grubun arasında kalıyorsa hata biyolojik olarak anlamlıdır (ör. CD8 T → NK)."),
    buildForm(container, meta) {
      const reps = meta.representations;
      const sup = supervisedReps(reps);
      const picker = methodPicker(reps, { supervised: true, multi: false, initial: [sup.find((n) => /scFoundation/.test(n)) || sup[0]] });
      let clf = "LogReg";
      const pairs = el("input", { type: "number", value: 3, min: 1, max: 8 });
      const markers = el("input", { type: "number", value: 3, min: 1, max: 8 });
      container.append(el("h4", { class: "mb" }, "Temsil"), picker,
        el("label", { class: "field mt" }, "Sınıflandırıcı", select(state.system.classifiers.map((c) => ({ value: c, label: c })), clf, (v) => { clf = v; })),
        el("div", { class: "field-row mt" }, el("label", { class: "field" }, "İncelenecek çift sayısı", pairs), el("label", { class: "field" }, "Taraf başına marker gen", markers)));
      return {
        getParams() {
          const sel = picker.getSelected();
          if (!sel.length) throw new Error("Bir temsil seçin");
          return { method: sel[0], classifier: clf, n_pairs: Number(pairs.value), n_markers: Number(markers.value) };
        },
      };
    },
    renderResult(container, res) {
      const d = res.data;
      container.append(el("div", { class: "tiles" },
        tile("Temsil", d.method, d.classifier),
        tile("Makro F1", fmt.f4(d.metrics.macro_f1), `Doğruluk ${fmt.f4(d.metrics.accuracy)}`),
        tile("En sık karışma", d.top_confusions[0] ? `${d.top_confusions[0].true} → ${d.top_confusions[0].pred}` : "yok", d.top_confusions[0] ? `${d.top_confusions[0].count} hücre` : "")));
      const cm = d.confusion;
      const norm = cm.map((row) => { const s = row.reduce((a, b) => a + b, 0) || 1; return row.map((v) => v / s); });
      container.append(el("div", {},
        card("Karışıklık matrisi", "Satır = gerçek, sütun = tahmin; renk satır içi oran",
          matrixTable(d.classes, d.classes, norm, { corner: "gerçek \\ tahmin", min: 0, max: 1, diagonal: true, display: (i, j) => cm[i][j], fmt: (v) => fmt.int(v), title: (i, j) => `${d.classes[i]} → ${d.classes[j]}: ${cm[i][j]}` })),
        card("En sık karışan çiftler", null, dataTable([
          { key: "true", label: "Gerçek tip" }, { key: "pred", label: "Tahmin" }, { key: "count", label: "Hücre", num: true, heat: "col" },
        ], d.top_confusions, { sortKey: "count", filename: "karisan_ciftler.csv" }))));
      const groupColors = [seriesColor(0), seriesColor(1), seriesColor(2)];
      for (const p of d.focus_pairs) {
        const c = card(`${p.true} → ${p.pred} (${p.count} hücre)`, `Soldaki genler ${p.true} için, sağdakiler ${p.pred} için ayırt edicidir (log1p CP10K ortalama ifade).`);
        barChart(c, {
          labels: p.markers.map((m) => m.gene),
          series: [
            { label: `${p.true} (doğru)`, data: p.markers.map((m) => m.true_correct), color: groupColors[0] },
            { label: `${p.true} → ${p.pred} olarak yanlış`, data: p.markers.map((m) => m.misclassified), color: groupColors[1] },
            { label: `${p.pred} (doğru)`, data: p.markers.map((m) => m.pred_correct), color: groupColors[2] },
          ],
          title: "Ortalama ifade (log1p)", digits: 3,
        });
        const midCount = p.markers.filter((m) => m.misclassified != null && m.misclassified >= Math.min(m.true_correct, m.pred_correct) && m.misclassified <= Math.max(m.true_correct, m.pred_correct)).length;
        c.append(el("div", { class: "help mt" }, `${p.markers.length} marker genin ${midCount} tanesinde yanlış sınıflanan hücrelerin ifadesi iki doğru grubun arasında kalıyor`,
          midCount >= p.markers.length / 2 ? " → hatalar büyük ölçüde biyolojik geçiş sınırındaki hücrelerde." : "."));
        container.append(c);
      }
    },
  });
}
