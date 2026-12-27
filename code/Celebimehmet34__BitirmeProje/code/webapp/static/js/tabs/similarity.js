// Page 11 — Representation Space Similarity (Linear CKA & k-NN Neighborhood Overlap + Fusion Synergy).
import { analysisPage } from "../analysis.js";
import { card, clear, dataTable, downloadCSV, el, fmt, kindColor, methodPicker, seg, select, seqColor } from "../ui.js";
import { tile } from "./classification.js";

export function renderSimilarity(view) {
  analysisPage(view, {
    key: "rep_similarity",
    title: "7. Temsil Uzayı Benzerliği",
    description: "Farklı temel ve taban modellerin ürettiği hücre gömme uzaylarının birbirine ne kadar benzediğini ek model çıkarımı yapmadan Doğrusal CKA ve k-NN komşuluk örtüşmesiyle (Jaccard) ölçer.",
    explain: el("div", {},
      el("div", {}, el("b", {}, "Doğrusal CKA: "), "Boyut farklarına ve ortogonal döndürmelere duyarsız [0, 1] benzerlik skoru. 1 = özdeş global geometri."),
      el("div", { class: "mt" }, el("b", {}, "k-NN Jaccard Örtüşmesi: "), "Her hücrenin en yakın k komşusunun iki temsil uzayında ne kadar örtüştüğünü ölçer (yerel komşuluk tutarlılığı)."),
      el("div", { class: "mt" }, el("b", {}, "Füzyon sinerjisi: "), "Yüksek tekil başarıya sahip fakat düşük CKA benzerlikli modeller birbirini tamamlayan güçlü füzyon adaylarıdır.")),
    buildForm(container, meta) {
      const reps = meta.representations;
      const initial = Object.keys(reps).filter((n) => !/scBERT \(mean all\)|scBERT \(max\)/.test(n));
      const picker = methodPicker(reps, { supervised: false, initial: initial.length >= 2 ? initial : Object.keys(reps) });
      const incRaw = el("input", { type: "checkbox", checked: true });
      let knnMetric = "cosine";
      const maxCells = el("input", { type: "number", value: 5000, min: 500, max: 20000, step: 500 });
      container.append(
        el("h4", { class: "mb" }, "Temsiller (en az 2)"), picker,
        el("label", { class: "check mt" }, incRaw, "Ham sayım matrisini (Raw Counts) dahil et"),
        el("div", { class: "field-row mt" },
          el("label", { class: "field" }, "k-NN mesafe metriği", select([
            { value: "cosine", label: "Kosinüs (varsayılan)" },
            { value: "euclidean", label: "Öklid" },
          ], knnMetric, (v) => { knnMetric = v; })),
          el("label", { class: "field" }, "Maks. hücre (alt örnekleme)", maxCells)),
        el("div", { class: "help" }, "Hücre sayısı bu eşiği aşarsa (ör. PBMC 68k) sabit tohumlu tabakalı alt örnekleme uygulanır. k = 10, 15, 30 birlikte hesaplanır."));
      return {
        getParams() {
          const methods = picker.getSelected();
          if (methods.length + (incRaw.checked ? 1 : 0) < 2) throw new Error("En az 2 temsil seçin");
          return {
            methods,
            include_raw: incRaw.checked,
            knn_metric: knnMetric,
            max_cells: Number(maxCells.value) || 5000,
          };
        },
      };
    },
    renderResult,
  });
}

function renderResult(container, res) {
  const d = res.data;
  const gm = d.group_means || {};

  // ---- KPI Tiles
  container.append(el("div", { class: "tiles" },
    tile("Hücre sayısı", fmt.int(d.n_cells_used), d.subsampled ? `${fmt.int(d.n_cells_total)} hücreden tabakalı alt küme` : "Tüm hücreler kullanıldı"),
    tile("Karşılaştırılan temsil", d.methods.length, `k-NN: ${d.knn_metric === "cosine" ? "kosinüs" : "Öklid"} · ${d.seconds ?? "–"} sn`),
    tile("Ort. FM ↔ FM CKA", gm.fm_vs_fm != null ? fmt.f4(gm.fm_vs_fm) : "–", "Temel modeller arası ortalama"),
    tile("Ort. FM ↔ Taban CKA", gm.fm_vs_base != null ? fmt.f4(gm.fm_vs_base) : "–", "Temel vs. klasik/üretken")));

  // ---- Interactive Hierarchically Clustered Similarity Heatmap
  let activeMetric = "cka";
  let activeK = String(d.default_k || 15);
  let useCluster = true;

  const heatCard = card(
    "Temsil Uzayı Benzerlik Isı Haritası",
    "Satır ve sütunlardaki renkli noktalar model türünü (Foundation Model vs. Taban/Üretken) ayırır. Hiyerarşik kümeleme benzer uzayları yan yana gruplar.",
  );
  const kSegWrap = el("span", { hidden: true });
  const kSeg = seg(
    (d.knn_k_values || [10, 15, 30]).map((k) => ({ value: String(k), label: `k = ${k}` })),
    activeK,
    (v) => { activeK = v; drawMatrix(); },
  );
  kSegWrap.append(kSeg);

  const clusterChk = el("input", { type: "checkbox", checked: true });
  clusterChk.addEventListener("change", () => { useCluster = clusterChk.checked; drawMatrix(); });

  const csvBtn = el("button", { class: "btn small", type: "button" }, "⬇ Matris CSV");
  const headControls = el("div", { class: "row", style: { gap: "8px", flexWrap: "wrap" } },
    seg([
      { value: "cka", label: "Doğrusal CKA" },
      { value: "knn", label: "k-NN Jaccard Örtüşmesi" },
    ], activeMetric, (v) => {
      activeMetric = v;
      kSegWrap.hidden = activeMetric !== "knn";
      drawMatrix();
    }),
    kSegWrap,
    el("label", { class: "check", style: { marginLeft: "4px" } }, clusterChk, "Kümelenmiş sıra"),
    csvBtn,
  );
  heatCard.querySelector(".card-head").append(headControls);

  const legend = el("div", { class: "legend" },
    ["foundation", "baseline", "harmony", "user"].filter((k) => d.methods.some((m) => m.kind === k)).map((k) =>
      el("span", {}, el("span", { class: "sw", style: { background: kindColor(k) } }),
        k === "foundation" ? "Foundation model" : k === "harmony" ? "Batch düzeltme" : k === "user" ? "Kullanıcı temsili" : "Taban / üretken")));
  const matHost = el("div");
  heatCard.append(legend, matHost);
  container.append(heatCard);

  let currentOrder = [];
  let currentMat = [];

  csvBtn.addEventListener("click", () => {
    const names = currentOrder.map((i) => d.methods[i].name);
    const cols = [{ key: "method", label: "Temsil" }, ...names.map((n, j) => ({ key: `c_${j}`, label: n }))];
    const rows = names.map((n, i) => {
      const r = { method: n };
      names.forEach((_, j) => { r[`c_${j}`] = currentMat[currentOrder[i]][currentOrder[j]]; });
      return r;
    });
    const tag = activeMetric === "cka" ? "linear_cka" : `knn_jaccard_k${activeK}`;
    downloadCSV(`temsil_benzerligi_${tag}.csv`, cols, rows);
  });

  function drawMatrix() {
    clear(matHost);
    const block = activeMetric === "cka" ? d.cka : d.knn_jaccard[activeK];
    const mat = block.matrix;
    const order = useCluster ? block.cluster_order : d.methods.map((_, i) => i);
    currentOrder = order;
    currentMat = mat;

    const ckaMat = d.cka.matrix;
    const knnMat = d.knn_jaccard[activeK]?.matrix || d.knn_jaccard[String(d.default_k)].matrix;

    // Color scale: [0, 1] for CKA; [0, max_offdiag] or [0, 1] for kNN so visual contrast stays sharp
    const offVals = [];
    for (let i = 0; i < mat.length; i++) for (let j = i + 1; j < mat.length; j++) offVals.push(mat[i][j]);
    const scaleMax = activeMetric === "cka" ? 1.0 : Math.max(0.5, ...offVals);

    const thead = el("thead", {}, el("tr", {},
      el("th", {}, activeMetric === "cka" ? "CKA" : `Jaccard (k=${activeK})`),
      order.map((idx) => {
        const m = d.methods[idx];
        return el("th", { class: "num", title: `${m.name} (${m.dim}D)` },
          el("span", { class: "kind-dot", style: { background: kindColor(m.kind), marginRight: "4px" } }),
          m.name);
      }),
    ));

    const tbody = el("tbody", {}, order.map((ri) => {
      const ma = d.methods[ri];
      return el("tr", {},
        el("th", { style: { textAlign: "left" } },
          el("span", { class: "kind-dot", style: { background: kindColor(ma.kind), marginRight: "6px" } }),
          ma.name,
          el("span", { class: "muted small", style: { marginLeft: "6px", fontWeight: 400 } }, `${ma.dim}D`),
        ),
        order.map((ci) => {
          const mb = d.methods[ci];
          const v = mat[ri][ci];
          const t = ri === ci ? 1 : Math.max(0, Math.min(1, v / scaleMax));
          const col = seqColor(t);
          const f1Hint = ma.macro_f1 != null && mb.macro_f1 != null
            ? `\nMakro F1: ${ma.name}=${fmt.f4(ma.macro_f1)}, ${mb.name}=${fmt.f4(mb.macro_f1)}`
            : "";
          const tip = `${ma.name} (${ma.dim}D) ↔ ${mb.name} (${mb.dim}D)\n` +
            `Doğrusal CKA: ${fmt.f4(ckaMat[ri][ci])} · k-NN Jaccard (k=${activeK}): ${fmt.f4(knnMat[ri][ci])}${f1Hint}`;
          const td = el("td", { class: "heat", title: tip }, fmt.f4(v));
          td.style.background = col.bg;
          td.style.color = col.fg;
          if (ri === ci) td.style.opacity = "0.75";
          return td;
        }),
      );
    }));
    matHost.append(el("div", { class: "table-wrap" }, el("table", { class: "data matrix" }, thead, tbody)));
  }
  drawMatrix();

  // ---- Summary Cards: Most Similar vs Most Complementary (Fusion Candidates)
  const simCard = card(
    "En Benzer Temsil Çiftleri",
    "En yüksek Doğrusal CKA skoruna sahip çiftler (birbirine en yakın global geometri).",
    pairListTable(d.most_similar, "en_benzer_ciftler.csv"),
  );
  const compCard = card(
    "En Tamamlayıcı (Füzyon Adayı) Çiftler",
    "Yüksek/rekabetçi başarı gösterip en düşük CKA örtüşmesine sahip çiftler — birlikte füzyondan en yüksek kazanç potansiyeli.",
    pairListTable(d.top_complementary, "tamamlayici_ciftler.csv"),
  );
  container.append(el("div", { class: "grid cols-2" }, simCard, compCard));
}

function pairListTable(pairs, filename) {
  if (!pairs || !pairs.length) return el("div", { class: "empty" }, "Yeterli çift bulunamadı.");
  const rows = pairs.map((p) => ({
    pair: `${p.method_a} ↔ ${p.method_b}`,
    kind_a: p.kind_a,
    kind_b: p.kind_b,
    method_a: p.method_a,
    method_b: p.method_b,
    cka: p.cka,
    knn: p.knn_jaccard,
    f1_pair: p.f1_a != null && p.f1_b != null ? `${fmt.f4(p.f1_a)} / ${fmt.f4(p.f1_b)}` : "–",
  }));
  return dataTable([
    {
      key: "pair", label: "Temsil Çifti", render: (_, r) => el("span", {},
        el("span", { class: "kind-dot", style: { background: kindColor(r.kind_a), marginRight: "5px" } }),
        r.method_a,
        el("span", { class: "muted", style: { margin: "0 5px" } }, "↔"),
        el("span", { class: "kind-dot", style: { background: kindColor(r.kind_b), marginRight: "5px" } }),
        r.method_b),
    },
    { key: "cka", label: "CKA", num: true, fmt: fmt.f4, heat: { min: 0, max: 1 } },
    { key: "knn", label: "k-NN Jacc.", num: true, fmt: fmt.f4 },
    { key: "f1_pair", label: "Tekil F1 (A / B)", num: true },
  ], rows, { filename });
}
