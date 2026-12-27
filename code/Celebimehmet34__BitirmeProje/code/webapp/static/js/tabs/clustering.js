// Tab — label-free clustering, batch integration and biological conservation (scIB-style).
import { analysisPage } from "../analysis.js";
import { barChart, labelledScatter } from "../charts.js";
import { card, dataTable, el, fmt, kindBadge, kindColor, methodPicker, notice } from "../ui.js";
import { tile } from "./classification.js";

const COLS = [
  ["ari_kmeans", "ARI", "K-means kümeleri ile gerçek hücre tipleri uyumu (Adjusted Rand Index)"],
  ["nmi_kmeans", "NMI", "Normalize karşılıklı bilgi"],
  ["asw_cell", "ASW hücre", "Hücre tiplerine göre siluet (0–1 ölçekli)"],
  ["avg_bio", "AvgBIO", "Biyolojik korunum: (ARI + NMI + ASW_cell) / 3"],
  ["asw_batch", "ASW batch", "Hücre tipi içinde batch karışımı (1 = iyi karışmış)"],
  ["graph_connectivity", "Graf bağl.", "Her hücre tipi kNN grafında tek parça mı"],
  ["ilisi_norm", "iLISI", "Komşuluklardaki batch çeşitliliği (normalize)"],
  ["avg_batch", "AvgBatch", "Batch entegrasyonu: (ASW_batch + Graf + iLISI) / 3"],
  ["overall_scib", "scIB", "Genel skor: 0,6·AvgBIO + 0,4·AvgBatch"],
  ["knn_purity_15", "kNN saflık", "15 komşudan aynı tipte olanların oranı"],
  ["cross_batch_purity_15", "Batch-arası saflık", "Farklı batch'teki komşulardan aynı tipte olanların oranı"],
  ["rare_class_asw", "Nadir sınıf ASW", "En küçük 2 sınıfın siluet skoru"],
  ["condition_asw_within_celltype", "Koşul ASW", "Hücre tipi içinde koşulların ayrışması (yüksek = koşul sinyali korunmuş)"],
];

export function renderClustering(view) {
  analysisPage(view, {
    key: "clustering",
    title: "5. Kümeleme, Batch Entegrasyonu ve Biyolojik Korunum",
    description: "Etiketsiz değerlendirme: temsil uzayında hücre tipleri ayrı kümeler oluşturuyor mu (AvgBIO), farklı donör/batch'ler iyi karışıyor mu (AvgBatch)? scIB tarzı ölçütler kullanılır.",
    explain: el("div", {}, el("b", {}, "Harmony "), "batch etiketini kullanan bir düzeltme yöntemi olduğu için yalnızca bu analizde seçilebilir."),
    buildForm(container, meta) {
      const reps = meta.representations;
      const picker = methodPicker(reps, { initial: Object.keys(reps).filter((n) => !/scBERT \(mean all\)/.test(n)) });
      container.append(el("h4", { class: "mb" }, "Temsiller"), picker);
      return {
        getParams() {
          const methods = picker.getSelected();
          if (!methods.length) throw new Error("En az bir temsil seçin");
          return { methods };
        },
      };
    },
    renderResult,
  });
}

function renderResult(container, res) {
  const d = res.data;
  const names = Object.keys(d.methods);
  const rows = names.map((n) => ({ method: n, ...d.methods[n] }));
  if (d.pseudo_batch) container.append(notice("warn", "Bu veri setinde batch sütunu seçilmediği için batch entegrasyonu ölçütleri (AvgBatch, iLISI …) anlamlı değildir."));
  const top = (k) => [...rows].sort((a, b) => b[k] - a[k])[0];
  const tb = top("overall_scib"), tbio = top("avg_bio"), tbat = top("avg_batch");
  container.append(el("div", { class: "tiles" },
    tile("En yüksek scIB", tb.method, fmt.f4(tb.overall_scib)),
    tile("En iyi biyolojik korunum", tbio.method, `AvgBIO ${fmt.f4(tbio.avg_bio)}`),
    tile("En iyi batch karışımı", tbat.method, `AvgBatch ${fmt.f4(tbat.avg_batch)}`)));

  const usedCols = COLS.filter(([k]) => rows.some((r) => typeof r[k] === "number"));
  container.append(card("Tüm ölçütler", "Her sütun kendi içinde renklendirilmiştir (koyu = yüksek = iyi). Başlığın üzerine gelince açıklama görünür.",
    dataTable([
      { key: "method", label: "Yöntem" },
      { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
      ...usedCols.map(([k, l, t]) => ({ key: k, label: l, title: t, num: true, heat: "col", best: "max", fmt: fmt.f4 })),
    ], rows, { sortKey: "overall_scib", filename: "kumeleme_entegrasyon.csv" })));

  const order = [...names].sort((a, b) => d.methods[b].overall_scib - d.methods[a].overall_scib);
  const c1 = card("AvgBIO, AvgBatch ve genel scIB skoru", "Yöntemler genel skora göre sıralı");
  const c2 = card("Biyoloji – entegrasyon dengesi", "Sağ üst köşe ideal: hem hücre tiplerini ayırıyor hem batch'leri karıştırıyor. Renk = yöntem türü.");
  container.append(el("div", { class: "grid cols-2" }, c1, c2));
  barChart(c1, {
    labels: order,
    series: [
      { label: "AvgBIO", data: order.map((n) => d.methods[n].avg_bio) },
      { label: "AvgBatch", data: order.map((n) => d.methods[n].avg_batch) },
      { label: "scIB", data: order.map((n) => d.methods[n].overall_scib) },
    ],
    horizontal: true, min: 0, max: 1, height: order.length > 6 ? "tall" : "",
  });
  labelledScatter(c2, {
    points: names.map((n) => ({ x: d.methods[n].avg_bio, y: d.methods[n].avg_batch, label: n, color: kindColor(d.methods[n].kind) })),
    xTitle: "AvgBIO (biyolojik korunum)", yTitle: "AvgBatch (batch karışımı)", height: order.length > 6 ? "tall" : "",
  });

  const c3 = card("Biyolojik anlamlılık", "Komşuluk saflığı: bir hücrenin en yakın 15 komşusunun aynı tipte olma oranı. Batch-arası saflık yalnızca farklı batch'teki komşulara bakar.");
  container.append(c3);
  const order2 = [...names].sort((a, b) => d.methods[b].cross_batch_purity_15 - d.methods[a].cross_batch_purity_15);
  barChart(c3, {
    labels: order2,
    series: [
      { label: "kNN saflık", data: order2.map((n) => d.methods[n].knn_purity_15) },
      { label: "Batch-arası saflık", data: order2.map((n) => d.methods[n].cross_batch_purity_15) },
      { label: "Nadir sınıf ASW", data: order2.map((n) => d.methods[n].rare_class_asw) },
    ],
    horizontal: true, min: 0, max: 1, height: order2.length > 6 ? "tall" : "",
  });
}
