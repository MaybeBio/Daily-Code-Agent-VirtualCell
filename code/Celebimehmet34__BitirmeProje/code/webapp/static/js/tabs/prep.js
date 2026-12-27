// Tab 2 — preparation progress, QC charts, representations and foundation models.
import { api } from "../api.js";
import { barChart, destroyAllCharts, histogram } from "../charts.js";
import { navigate, refreshMeta, state } from "../state.js";
import { card, clear, el, fmt, jobPanel, kindBadge, matrixTable, notice, toast } from "../ui.js";
import { statusBadge } from "./data.js";

let pollTimer = null;
export function stopPrepPolling() { if (pollTimer) { clearTimeout(pollTimer); pollTimer = null; } }

const STEP_ICON = { pending: "·", running: "⟳", done: "✓", error: "!", skipped: "–" };

export function renderPrep(view) {
  stopPrepPolling();
  const m = state.meta;
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "2. Ön Hazırlık"),
    el("p", {}, "Veri, her yöntemin beklediği biçime otomatik getirilir: ham sayım tespiti, gen kimlikleri, tabakalı alt örnekleme, normalizasyon, taban temsiller ve foundation model embedding'leri."))));
  if (!m) {
    view.append(card(null, null, el("div", { class: "empty" }, el("div", { class: "big" }, "Veri seti seçilmedi"),
      el("button", { class: "btn primary", onclick: () => navigate("data") }, "Veri yükle"))));
    return;
  }
  // Job panels first: a freshly queued preparation has no step list yet.
  const jobArea = el("div");
  view.append(jobArea);
  const reload = async () => { await refreshMeta(); if (state.tab === "prep") navigate("prep"); };
  const prepJob = (m.active_jobs || []).find((j) => j.kind === "prepare");
  if (prepJob) {
    jobArea.append(jobPanel(prepJob, {
      onDone: async () => { toast("Ön hazırlık tamamlandı"); await reload(); },
      onError: async (e) => { toast(`Ön hazırlık hatası: ${e.message}`, true); await reload(); },
    }));
  }
  for (const j of (m.active_jobs || []).filter((x) => x.kind === "model")) {
    jobArea.append(jobPanel(j, { onDone: reload, onError: reload }));
  }
  const busy = ["preparing", "queued"].includes(m.status);
  // While busy, keep the step list live and re-render the full page once it finishes.
  const startPolling = (draw) => {
    const poll = async () => {
      const fresh = await refreshMeta();
      if (!fresh || state.tab !== "prep") return;
      if (!["preparing", "queued"].includes(fresh.status) || (!m.prep && fresh.prep)) { navigate("prep"); return; }
      if (draw && fresh.prep) draw(fresh);
      pollTimer = setTimeout(poll, 1500);
    };
    pollTimer = setTimeout(poll, 1500);
  };

  if (!m.prep) {
    if (busy) {
      view.append(card(null, null, el("div", { class: "empty" }, el("div", { class: "big" }, el("span", { class: "spin" }, "⟳"), " Ön hazırlık sırada, birazdan başlayacak…"))));
      startPolling(null);
      return;
    }
    view.append(card(null, null, el("div", { class: "empty" }, el("div", { class: "big" }, "Ön hazırlık henüz başlatılmadı"),
      el("div", { class: "mb" }, "Veri Yükleme sekmesinde sütunları seçip başlatın."),
      el("button", { class: "btn primary", onclick: () => navigate("data") }, "Yapılandırmaya git"))));
    return;
  }

  const stepsBox = el("div", { class: "steps" });
  const drawSteps = (meta) => {
    clear(stepsBox);
    for (const s of meta.prep.steps) {
      stepsBox.append(el("div", { class: `step ${s.status}` },
        el("div", { class: "ico" }, s.status === "running" ? el("span", { class: "spin" }, "⟳") : STEP_ICON[s.status]),
        el("div", {}, el("div", { class: "t" }, s.title), s.detail ? el("div", { class: "d" }, s.detail) : null),
        el("div", { class: "s" }, s.seconds != null ? `${fmt.f2(s.seconds)} sn` : "")));
    }
  };
  drawSteps(m);

  const warnings = (m.prep.warnings || []).map((w) => notice("warn", "⚠", el("div", {}, w)));
  const head = el("div", { class: "row" }, statusBadge(m.status), m.prep.error ? el("span", { class: "badge bad" }, m.prep.error) : null);
  view.append(el("div", { class: "grid cols-2" },
    card("Hazırlık adımları", null, head, el("div", { class: "mt" }), stepsBox),
    card("Özet", null, summaryTiles(m), ...warnings,
      m.status === "ready" ? el("div", { class: "btn-row mt" },
        el("a", { class: "btn small", href: `/api/datasets/${m.id}/download/prepared` }, "⬇ Hazırlanmış veri (.h5ad)"),
        el("a", { class: "btn small", href: `/api/datasets/${m.id}/download/manifest` }, "⬇ Hücre listesi (CSV)"),
        el("button", { class: "btn small", onclick: () => navigate("data") }, "Yapılandırmayı değiştir")) : null)));

  if (busy) { startPolling(drawSteps); return; }

  if (m.status !== "ready") return;
  view.append(el("div", { style: { height: "18px" } }));
  view.append(qcSection(m));
  view.append(repsSection(m));
  view.append(modelsSection(m));
  view.append(card("Sıradaki adım", null, el("div", { class: "row" },
    el("span", {}, "Veri hazır. Soldaki menüden bir analiz seçin:"),
    el("button", { class: "btn primary", onclick: () => navigate("classification") }, "Sınıflandırma →"),
    el("button", { class: "btn", onclick: () => navigate("clustering") }, "Kümeleme & Entegrasyon →"),
    el("button", { class: "btn", onclick: () => navigate("visual") }, "Görselleştirme →"))));
}

function summaryTiles(m) {
  const s = m.prep.summary || {};
  const q = m.prep.qc || {};
  const t = (label, value, hint) => el("div", { class: "tile" }, el("div", { class: "label" }, label), el("div", { class: "value" }, value), hint ? el("div", { class: "hint" }, hint) : null);
  return el("div", { class: "tiles" },
    t("Hücre", fmt.int(s.n_cells), s.original_cells && s.n_cells !== s.original_cells ? `orijinal ${fmt.int(s.original_cells)}` : null),
    t("Gen", fmt.int(s.n_genes), s.n_ensembl != null ? `${fmt.int(s.n_ensembl)} Ensembl eşli` : null),
    t("Hücre tipi", s.n_classes ?? "–", s.label_key ? `sütun: ${s.label_key}` : null),
    t("Batch / donör", s.pseudo_batch ? "—" : (s.n_batches ?? "–"), s.pseudo_batch ? "5 katlı CV" : (s.batch_key ? `sütun: ${s.batch_key}` : null)),
    t("Medyan sayım/hücre", q.median_counts != null ? fmt.int(Math.round(q.median_counts)) : "–"),
    t("Seyreklik", q.sparsity != null ? fmt.pct(q.sparsity) : "–", "sıfır olan hücre×gen oranı"));
}

function qcSection(m) {
  const q = m.prep.qc || {};
  const wrap = el("div", { class: "grid cols-2", style: { marginBottom: "18px" } });
  const c1 = card("Hücre tipi dağılımı", "Hazırlanan veride her sınıftaki hücre sayısı");
  const c2 = card(m.prep.summary.pseudo_batch ? "CV katları" : "Batch / donör dağılımı", "Her batch'teki hücre sayısı");
  const c3 = card("Hücre başına toplam sayım", "log ölçekte dağılım (UMI)");
  const c4 = card("Hücre başına tespit edilen gen", "Sıfır olmayan gen sayısı");
  wrap.append(c1, c2, c3, c4);
  setTimeout(() => {
    const cc = Object.entries(q.class_counts || {}).sort((a, b) => b[1] - a[1]);
    barChart(c1, { labels: cc.map((x) => x[0]), series: [{ label: "Hücre", data: cc.map((x) => x[1]) }], horizontal: true, digits: 0 });
    const bc = Object.entries(q.batch_counts || {});
    barChart(c2, { labels: bc.map((x) => x[0]), series: [{ label: "Hücre", data: bc.map((x) => x[1]) }], horizontal: bc.length > 6, digits: 0 });
    if (q.total_counts_hist) histogram(c3, { ...q.total_counts_hist, xTitle: "Toplam sayım", logLabel: true });
    if (q.genes_detected_hist) histogram(c4, { ...q.genes_detected_hist, xTitle: "Tespit edilen gen" });
  });
  const out = el("div", {}, wrap);
  if (q.batch_by_class) {
    const bb = q.batch_by_class;
    out.append(card("Batch × hücre tipi", "Her hücreden kaç tane hangi batch'te — LOGO testinde bir batch dışarıda bırakıldığında eğitimde kalan sınıfları gösterir",
      matrixTable(bb.batches, bb.classes, bb.values, { corner: "batch \\ tip", fmt: (v) => fmt.int(v) })));
  }
  return out;
}

function repsSection(m) {
  const reps = Object.entries(m.representations || {});
  const tbody = el("tbody", {}, reps.map(([name, r]) => el("tr", {},
    el("td", {}, el("b", {}, name)),
    el("td", {}, kindBadge(r.kind)),
    el("td", { class: "num" }, r.dim),
    el("td", { class: "small" }, r.source),
    el("td", { class: "small" }, r.fold_refit ? "Denetimli testte her katta eğitim verisine yeniden uydurulur" : r.supervised_ok === false ? "Yalnızca etiketsiz analizlerde" : "Sabit embedding"),
    el("td", {}, r.kind === "user" || r.kind === "foundation" ? el("button", {
      class: "btn small danger", onclick: async () => {
        if (!confirm(`${name} kaldırılsın mı?`)) return;
        await api.deleteRep(m.id, name); await refreshMeta(); navigate("prep");
      },
    }, "Kaldır") : null))));
  return card("Hazır temsiller", `${reps.length} temsil analizlerde kullanılabilir`,
    el("div", { class: "table-wrap" }, el("table", { class: "data" },
      el("thead", {}, el("tr", {}, ["Temsil", "Tür", "Boyut", "Kaynak", "Değerlendirme", ""].map((h, i) => el("th", { class: i === 2 ? "num" : "" }, h)))), tbody)),
    uploadForm(m, null));
}

function modelsSection(m) {
  const models = state.system?.models || {};
  const grid = el("div", { class: "grid cols-2" });
  for (const [key, mm] of Object.entries(models)) {
    const st = m.fm_status?.[key] || { status: "not_requested", detail: "" };
    const ov = st.gene_overlap;
    const badge = st.status === "done" ? el("span", { class: "badge good" }, "✓ hazır")
      : st.status === "error" ? el("span", { class: "badge bad" }, "hata")
      : el("span", { class: "badge warn" }, "embedding yok");
    grid.append(el("div", { class: "fm-card" },
      el("div", { class: "row between" }, el("span", { class: "name" }, mm.display), badge),
      st.detail ? el("div", { class: "small muted" }, st.detail) : null,
      el("dl", { class: "kv" },
        el("dt", {}, "Girdi"), el("dd", {}, mm.input),
        el("dt", {}, "Hücre vektörü"), el("dd", {}, mm.pooling),
        ov ? el("dt", {}, "Gen eşleşmesi") : null,
        ov ? el("dd", {}, ov.matched != null ? `${fmt.int(ov.matched)}${ov.vocab ? ` / ${fmt.int(ov.vocab)} model geni` : ""}` : (ov.ensembl_mapped != null ? `${fmt.int(ov.ensembl_mapped)} gen Ensembl kimlikli` : "–")) : null,
        el("dt", {}, "Betik"), el("dd", {}, el("code", {}, mm.script))),
      mm.runnable
        ? el("button", { class: "btn small primary", onclick: async () => { try { await api.runModel(m.id, key); await refreshMeta(); navigate("prep"); } catch (e) { toast(e.message, true); } } }, st.status === "done" ? "↻ Yeniden çalıştır" : "▶ Bu veride çalıştır")
        : el("details", { class: "small muted" }, el("summary", {}, st.status === "done" ? "Bu bilgisayarda yeniden çalıştırılamıyor (neden?)" : "Bu bilgisayarda çalıştırılamıyor (neden?)"),
          el("div", { class: "mt" }, mm.reasons.join(" "))),
      st.status !== "done" ? uploadForm(m, key) : null));
  }
  return card("Foundation modeller", "Model ağırlıkları ve GPU varsa projedeki resmi betikler (work/run_*_local.py) çalıştırılır. Yoksa embedding'i başka bir ortamda (ör. Colab) hazırlanmış veriyle üretip buradan yükleyebilirsiniz.", grid);
}

function uploadForm(m, modelKey) {
  const models = state.system?.models || {};
  const fileInput = el("input", { type: "file", accept: ".h5ad,.csv,.tsv,.npy" });
  const nameInput = el("input", { type: "text", placeholder: "Temsil adı", value: modelKey ? models[modelKey].display : "" });
  const obsmInput = el("input", { type: "text", placeholder: "obsm anahtarı (isteğe bağlı)" });
  const btn = el("button", { class: "btn small" }, "⬆ Embedding yükle");
  btn.addEventListener("click", async () => {
    const f = fileInput.files[0];
    if (!f) { toast("Dosya seçin", true); return; }
    const fd = new FormData();
    fd.append("file", f);
    fd.append("name", nameInput.value.trim() || f.name);
    fd.append("model", modelKey || "");
    fd.append("obsm_key", obsmInput.value.trim());
    btn.disabled = true; btn.textContent = "Yükleniyor…";
    try {
      const r = await api.upload(`/api/datasets/${m.id}/embeddings`, fd);
      toast(`Eklendi: ${r.registered.join(", ")}`);
      await refreshMeta(); navigate("prep");
    } catch (e) { toast(e.message, true); btn.disabled = false; btn.textContent = "⬆ Embedding yükle"; }
  });
  return el("details", { class: "mt" },
    el("summary", {}, modelKey ? "Hazır embedding dosyası yükle" : "Kendi temsilinizi ekleyin (başka bir model / yöntem)"),
    el("div", { class: "small muted mt" }, ".h5ad (hücre kimlikleri obs_names ile eşleşir), .csv/.tsv (ilk sütun hücre kimliği) veya .npy (satırlar hazırlanan hücre sırasıyla). Hücre listesi ve hazırlanmış veri yukarıdan indirilebilir."),
    el("div", { class: "field-row mt" }, fileInput, nameInput, obsmInput),
    btn);
}

export function leavePrep() { stopPrepPolling(); destroyAllCharts(); }
