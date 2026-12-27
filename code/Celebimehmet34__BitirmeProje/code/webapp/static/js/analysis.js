// Generic layout for an analysis tab: settings form → background job → results + history.
import { api } from "./api.js";
import { destroyAllCharts } from "./charts.js";
import { isReady, navigate, refreshMeta, state } from "./state.js";
import { card, clear, el, fmt, jobPanel, notice, toast } from "./ui.js";

export function notReady(view, title) {
  view.append(el("div", { class: "page-head" }, el("div", {}, el("h2", {}, title))));
  const m = state.meta;
  let msg = "Önce bir veri seti seçin veya yükleyin.";
  if (m && m.status !== "ready") msg = m.status === "preparing" || m.status === "queued" ? "Ön hazırlık devam ediyor; bitince bu sekme kullanılabilir." : "Bu veri setinin ön hazırlığı henüz yapılmadı.";
  view.append(card(null, null, el("div", { class: "empty" },
    el("div", { class: "big" }, msg),
    el("div", { class: "btn-row", style: { justifyContent: "center", marginTop: "12px" } },
      el("button", { class: "btn primary", onclick: () => navigate(m ? "prep" : "data") }, m ? "Ön hazırlığa git" : "Veri yükle")))));
}

/**
 * spec: { key, title, description, explain, buildForm(container, meta) -> {getParams() -> params | throws},
 *         renderResult(container, result, meta) }
 */
export function analysisPage(view, spec) {
  if (!isReady()) return notReady(view, spec.title);
  const meta = state.meta;

  view.append(el("div", { class: "page-head" }, el("div", {}, el("h2", {}, spec.title), el("p", {}, spec.description))));

  const formBody = el("div");
  const form = spec.buildForm(formBody, meta);
  const runBtn = el("button", { class: "btn primary", type: "button", style: { width: "100%", marginTop: "14px" } }, "▶ Analizi çalıştır");
  const formCard = card("Ayarlar", "Karşılaştırmak istediğiniz yöntemleri seçin", formBody, runBtn,
    spec.explain ? el("div", { class: "explain mt" }, spec.explain) : null);

  const jobArea = el("div");
  const historySel = el("select", { class: "history-select" });
  const delBtn = el("button", { class: "btn small danger", type: "button", title: "Bu sonucu sil" }, "Sil");
  const resultArea = el("div");
  const right = el("div", {},
    jobArea,
    el("div", { class: "row between mb" },
      el("div", { class: "row" }, el("span", { class: "muted small" }, "Sonuç:"), historySel, delBtn),
      el("span", { class: "muted small", id: "result-stamp" })),
    resultArea);

  view.append(el("div", { class: "grid side" }, formCard, right));

  let currentRid = null;

  async function loadHistory(selectId) {
    const list = await api.results(meta.id, spec.key);
    clear(historySel);
    if (!list.length) {
      historySel.append(el("option", { value: "" }, "Henüz sonuç yok"));
      historySel.disabled = true; delBtn.disabled = true;
      clear(resultArea).append(card(null, null, el("div", { class: "empty" },
        el("div", { class: "big" }, "Henüz bu analiz çalıştırılmadı"),
        el("div", {}, "Soldan yöntemleri seçip “Analizi çalıştır” düğmesine basın. Sonuçlar burada tablo ve grafik olarak görünecek."))));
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
      document.getElementById("result-stamp").textContent = `Kaydedildi: ${fmt.date(res.created)}`;
      spec.renderResult(resultArea, res, meta);
    } catch (e) {
      clear(resultArea).append(notice("bad", `Sonuç açılamadı: ${e.message}`));
    }
  }

  historySel.addEventListener("change", () => showResult(historySel.value));
  delBtn.addEventListener("click", async () => {
    if (!currentRid || !confirm("Bu sonuç kalıcı olarak silinsin mi?")) return;
    await api.deleteResult(meta.id, currentRid);
    toast("Sonuç silindi");
    loadHistory();
  });

  function attach(job) {
    state.jobs[spec.key] = job;
    runBtn.disabled = true;
    clear(jobArea).append(jobPanel(job, {
      onDone: async (j) => {
        delete state.jobs[spec.key];
        runBtn.disabled = false;
        if (state.tab !== spec.key) return;
        toast(`${spec.title} tamamlandı`);
        await refreshMeta();
        if (j.result && j.result.result_id) await loadHistory(j.result.result_id);
      },
      onError: (e) => {
        delete state.jobs[spec.key];
        runBtn.disabled = false;
        if (state.tab === spec.key && e.job?.status === "error") toast(`Hata: ${e.message}`, true);
      },
    }));
  }

  runBtn.addEventListener("click", async () => {
    let params;
    try { params = form.getParams(); } catch (e) { toast(e.message, true); return; }
    try {
      const job = await api.analysis(meta.id, spec.key, params);
      attach(job);
    } catch (e) { toast(e.message, true); }
  });

  const running = state.jobs[spec.key];
  if (running && running.dataset_id === meta.id) attach(running);

  const pending = state.pendingResult && state.pendingResult.analysis === spec.key ? state.pendingResult.id : null;
  state.pendingResult = null;
  loadHistory(pending);
}

// Shared helpers for result renderers --------------------------------------
export function section(title, sub, ...body) { return card(title, sub, ...body); }
