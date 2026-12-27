// Tab — 2-D projections (t-SNE / PCA) of representations, side by side.
import { notReady } from "../analysis.js";
import { api, watchJob } from "../api.js";
import { categoryScatter } from "../charts.js";
import { isReady, state } from "../state.js";
import { card, clear, el, seg, select, toast } from "../ui.js";

const cache = new Map(); // `${ds}|${method}|${algo}` -> projection payload

export function renderVisual(view) {
  if (!isReady()) return notReady(view, "6. Temsil Uzayı Görselleştirme");
  const meta = state.meta;
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "6. Temsil Uzayı Görselleştirme"),
    el("p", {}, "Her temsili 2 boyuta indirip hücreleri hücre tipi, batch veya koşula göre renklendirin. İki yöntemi yan yana koyarak hangi uzayda hücre tiplerinin daha iyi ayrıştığını, batch'lerin ne kadar karıştığını görün."))));
  const names = Object.keys(meta.representations);
  const pref = (re) => names.find((n) => re.test(n));
  const left = panel(meta, pref(/HVG \+ PCA/) || names[0]);
  const right = panel(meta, pref(/scFoundation|Geneformer|scGPT/) || pref(/Harmony/) || names[1] || names[0]);
  view.append(el("div", { class: "grid cols-2" }, left, right));
  view.append(el("div", { class: "explain mt" },
    el("b", {}, "Okuma ipucu: "), "Hücre tipine göre renklendirmede aynı renkler tek bir kümede toplanıyorsa temsil biyolojiyi iyi koruyor demektir. Batch'e göre renklendirmede renkler iç içe geçiyorsa batch etkisi düşüktür. t-SNE mesafeleri yalnızca yerel komşuluk için anlamlıdır."));
}

function panel(meta, initial) {
  let method = initial, algo = "tsne", colorBy = "cell_type";
  const host = el("div");
  const colorOpts = [{ value: "cell_type", label: "Hücre tipi" }, { value: "batch", label: "Batch / donör" }];
  if (meta.prep?.summary?.has_condition) colorOpts.push({ value: "condition", label: "Koşul" });
  const methodSel = select(Object.keys(meta.representations).map((n) => ({ value: n, label: n })), method, (v) => { method = v; run(); });
  const tools = el("div", { class: "scatter-tools" },
    el("label", { class: "field" }, "Temsil", methodSel),
    el("label", { class: "field" }, "Yöntem", seg([{ value: "tsne", label: "t-SNE" }, { value: "pca", label: "PCA" }], algo, (v) => { algo = v; run(); })),
    el("label", { class: "field" }, "Renk", seg(colorOpts, colorBy, (v) => { colorBy = v; draw(); })));
  const c = card(null, null, tools, host);
  let data = null;

  function draw() {
    host.querySelectorAll("canvas").forEach((cv) => Chart.getChart(cv)?.destroy());
    clear(host);
    if (!data) return;
    categoryScatter(host, {
      x: data.x, y: data.y, categories: data[colorBy] || data.cell_type,
      xTitle: `${data.algorithm === "pca" ? "PC" : "t-SNE"} 1`, yTitle: `${data.algorithm === "pca" ? "PC" : "t-SNE"} 2`,
    });
  }
  async function run() {
    const key = `${meta.id}|${method}|${algo}`;
    if (cache.has(key)) { data = cache.get(key); draw(); return; }
    clear(host).append(el("div", { class: "empty" }, el("span", { class: "spin" }, "⟳"), ` ${method} için ${algo === "tsne" ? "t-SNE" : "PCA"} hesaplanıyor…`));
    try {
      const job = await api.analysis(meta.id, "projection", { method, algorithm: algo });
      const done = await watchJob(job.id);
      cache.set(key, done.result);
      if (`${meta.id}|${method}|${algo}` === key) { data = done.result; draw(); }
    } catch (e) {
      clear(host).append(el("div", { class: "empty" }, `Hata: ${e.message}`));
      toast(e.message, true);
    }
  }
  setTimeout(run);
  return c;
}
