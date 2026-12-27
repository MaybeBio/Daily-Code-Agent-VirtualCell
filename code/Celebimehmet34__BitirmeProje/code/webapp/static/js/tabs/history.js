// Tab — overall summary (latest result of every analysis) and full result history.
import { notReady } from "../analysis.js";
import { api } from "../api.js";
import { isReady, navigate, refreshMeta, state } from "../state.js";
import { card, clear, dataTable, el, fmt, kindBadge, toast } from "../ui.js";

const ANALYSIS_LABEL = {
  classification: ["Sınıflandırma", "classification"],
  clustering: ["Kümeleme & entegrasyon", "clustering"],
  fusion: ["Füzyon", "fusion"],
  low_data: ["Az veri testi", "low_data"],
  cross_condition: ["Koşul geçişi", "cross_condition"],
  bio_errors: ["Hata analizi", "bio_errors"],
  rep_similarity: ["Temsil uzayı benzerliği", "rep_similarity"],
  harmony_impact: ["Harmony etkisi", "harmony_impact"],
};

export function renderHistory(view) {
  if (!isReady()) return notReady(view, "14. Genel Özet ve Sonuç Geçmişi");
  const meta = state.meta;
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "14. Genel Özet ve Sonuç Geçmişi"),
    el("p", {}, "Her analizin en son sonucunu tek tabloda birleştirir; tüm geçmiş çalıştırmalar aşağıda listelenir."))));
  const summaryHost = el("div");
  view.append(summaryHost);
  buildSummary(summaryHost, meta);

  const list = [...(meta.results || [])].sort((a, b) => b.created - a.created);
  const rows = list.map((r) => ({ ...r, type: ANALYSIS_LABEL[r.analysis]?.[0] || r.analysis }));
  view.append(card("Tüm sonuçlar", `${rows.length} kayıt`, rows.length ? dataTable([
    { key: "created", label: "Tarih", fmt: fmt.date, num: false },
    { key: "type", label: "Analiz" },
    { key: "title", label: "Başlık" },
    { key: "id", label: "", render: (id, r) => el("div", { class: "btn-row" },
      el("button", { class: "btn small", onclick: () => { state.pendingResult = { analysis: r.analysis, id }; navigate(ANALYSIS_LABEL[r.analysis][1]); } }, "Aç"),
      el("a", { class: "btn small", href: `/api/datasets/${meta.id}/results/${id}`, download: `${r.analysis}_${id}.json` }, "JSON"),
      el("button", { class: "btn small danger", onclick: async () => { if (!confirm("Silinsin mi?")) return; await api.deleteResult(meta.id, id); toast("Silindi"); await refreshMeta(); navigate("history"); } }, "Sil")) },
  ], rows, { sortKey: "created", filename: "sonuc_gecmisi.csv" }) : el("div", { class: "empty" }, "Henüz sonuç yok.")));
}

async function latest(meta, analysis) {
  const r = [...(meta.results || [])].filter((x) => x.analysis === analysis).sort((a, b) => b.created - a.created)[0];
  return r ? (await api.result(meta.id, r.id)).data : null;
}

async function buildSummary(host, meta) {
  host.append(el("div", { class: "muted mb" }, "Özet hazırlanıyor…"));
  const [cls, clu, low, cond, fus] = await Promise.all(["classification", "clustering", "low_data", "cross_condition", "fusion"].map((a) => latest(meta, a)));
  clear(host);
  if (!cls && !clu) {
    host.append(card("Genel özet", null, el("div", { class: "empty" },
      el("div", { class: "big" }, "Özet için önce sınıflandırma veya kümeleme analizini çalıştırın"),
      el("button", { class: "btn primary", onclick: () => navigate("classification") }, "Sınıflandırmaya git"))));
    return;
  }
  const methods = new Map();
  const get = (m) => { if (!methods.has(m)) methods.set(m, { method: m, kind: meta.representations[m]?.kind || "user" }); return methods.get(m); };
  if (cls) for (const [m, v] of Object.entries(cls.methods)) {
    const best = Object.entries(v.classifiers).reduce((a, b) => (b[1].macro_f1 > a[1].macro_f1 ? b : a));
    Object.assign(get(m), { f1: best[1].macro_f1, f1_clf: best[0], knn: v.classifiers["kNN-5"]?.macro_f1, rare: best[1].rare_class_mean_f1 });
  }
  if (clu) for (const [m, v] of Object.entries(clu.methods)) Object.assign(get(m), { bio: v.avg_bio, batch: v.avg_batch, scib: v.overall_scib });
  if (low) {
    const f0 = Math.min(...low.fractions);
    for (const r of low.rows.filter((x) => x.train_fraction === f0)) get(r.method).low = r.logreg_macro_f1_mean ?? r.knn5_macro_f1_mean;
  }
  if (cond) {
    for (const m of new Set(cond.rows.map((r) => r.method))) {
      const rs = cond.rows.filter((r) => r.method === m);
      get(m).cond = rs.reduce((s, r) => s + r.logreg_macro_f1, 0) / rs.length;
    }
  }
  const rows = [...methods.values()];
  const cols = [
    { key: "method", label: "Yöntem" },
    { key: "kind", label: "Tür", render: (v) => kindBadge(v) },
  ];
  if (cls) cols.push(
    { key: "f1", label: "En iyi Makro F1", num: true, fmt: fmt.f4, heat: "col", best: "max", title: "Sınıflandırma, en iyi sınıflandırıcı" },
    { key: "f1_clf", label: "Sınıflandırıcı" },
    { key: "knn", label: "kNN-5 F1", num: true, fmt: fmt.f4, heat: "col", best: "max" },
    { key: "rare", label: "Nadir sınıf F1", num: true, fmt: fmt.f4, heat: "col", best: "max" });
  if (clu) cols.push(
    { key: "bio", label: "AvgBIO", num: true, fmt: fmt.f4, heat: "col", best: "max" },
    { key: "batch", label: "AvgBatch", num: true, fmt: fmt.f4, heat: "col", best: "max" },
    { key: "scib", label: "scIB", num: true, fmt: fmt.f4, heat: "col", best: "max" });
  if (low) cols.push({ key: "low", label: `%${Math.round(Math.min(...low.fractions) * 100)} veriyle F1`, num: true, fmt: fmt.f4, heat: "col", best: "max" });
  if (cond) cols.push({ key: "cond", label: "Koşul geçişi F1", num: true, fmt: fmt.f4, heat: "col", best: "max", title: "İki yönün LogReg Makro F1 ortalaması" });

  const findings = [];
  const top = (k) => rows.filter((r) => typeof r[k] === "number").sort((a, b) => b[k] - a[k])[0];
  const isBase = (r) => r.kind === "baseline" || r.kind === "harmony";
  if (cls) {
    const t = top("f1");
    const bestBase = rows.filter((r) => isBase(r) && typeof r.f1 === "number").sort((a, b) => b.f1 - a.f1)[0];
    const bestFm = rows.filter((r) => r.kind === "foundation" && typeof r.f1 === "number").sort((a, b) => b.f1 - a.f1)[0];
    findings.push(`Sınıflandırmada en iyi: ${t.method} (${t.f1_clf}, Makro F1 ${fmt.f4(t.f1)}).`);
    if (bestBase && bestFm) {
      const diff = (bestFm.f1 - bestBase.f1) * 100;
      findings.push(`En iyi foundation model (${bestFm.method}) en iyi taban yöntemden (${bestBase.method}) ${Math.abs(diff).toLocaleString("tr-TR", { maximumFractionDigits: 2 })} puan ${diff >= 0 ? "önde" : "geride"}.`);
    }
    const tr = top("rare");
    if (tr) findings.push(`Nadir sınıflarda en başarılı: ${tr.method} (F1 ${fmt.f4(tr.rare)}).`);
  }
  if (clu) {
    const t = top("scib");
    findings.push(`Kümeleme/entegrasyonda en yüksek scIB: ${t.method} (${fmt.f4(t.scib)}).`);
  }
  if (low) { const t = top("low"); findings.push(`En az veriyle en dayanıklı: ${t.method} (Makro F1 ${fmt.f4(t.low)}).`); }
  if (cond) { const t = top("cond"); findings.push(`Koşul değişimine en dayanıklı: ${t.method} (ort. F1 ${fmt.f4(t.cond)}).`); }
  if (fus) {
    const singles = fus.rows.filter((r) => r.type === "single");
    const fused = fus.rows.filter((r) => r.type !== "single");
    if (singles.length && fused.length) {
      const bs = singles.reduce((a, b) => (b.macro_f1 > a.macro_f1 ? b : a));
      const bf = fused.reduce((a, b) => (b.macro_f1 > a.macro_f1 ? b : a));
      const g = (bf.macro_f1 - bs.macro_f1) * 100;
      findings.push(`Füzyon, en iyi tekil temsile göre ${g >= 0 ? "+" : ""}${g.toLocaleString("tr-TR", { maximumFractionDigits: 2 })} puan değişim sağladı (${bf.name}).`);
    }
  }
  host.append(card("Özet bulgular", `Veri seti: ${meta.name}`, el("ul", { style: { margin: 0, paddingLeft: "18px", lineHeight: 1.8 } }, findings.map((f) => el("li", {}, f)))));
  host.append(card("Yöntem bazında genel karşılaştırma", "Her analizin en son sonucu kullanılır. Renk her sütunda ayrı ölçeklenir; çerçeve sütunun en iyisidir.",
    dataTable(cols, rows, { sortKey: cls ? "f1" : "scib", filename: "genel_ozet.csv" })));
}
