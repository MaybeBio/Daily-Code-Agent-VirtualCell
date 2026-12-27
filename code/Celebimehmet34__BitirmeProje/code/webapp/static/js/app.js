// Entry point: navigation, header (dataset picker, device, jobs), theme.
import { api } from "./api.js";
import { destroyAllCharts } from "./charts.js";
import { isReady, loadDatasets, refreshMeta, selectDataset, setHooks, state } from "./state.js";
import { clear, el, toast } from "./ui.js";
import { renderClassification } from "./tabs/classification.js";
import { renderClustering } from "./tabs/clustering.js";
import { renderData, statusBadge } from "./tabs/data.js";
import { renderFineTuning } from "./tabs/finetuning.js";
import { renderHarmony } from "./tabs/harmony.js";
import { renderHistory } from "./tabs/history.js";
import { renderBio, renderCondition, renderFusion, renderLowData } from "./tabs/novel.js";
import { renderPrep, stopPrepPolling } from "./tabs/prep.js";
import { renderSignificance } from "./tabs/significance.js";
import { renderSimilarity } from "./tabs/similarity.js";
import { renderVisual } from "./tabs/visual.js";

const TABS = [
  { group: "Veri", id: "data", label: "Veri Yükleme", render: renderData },
  { group: "Veri", id: "prep", label: "Ön Hazırlık", render: renderPrep },
  { group: "Temel karşılaştırmalar", id: "classification", label: "Sınıflandırma", render: renderClassification, ready: true },
  { group: "Temel karşılaştırmalar", id: "finetuning", label: "İnce Ayar (Fine-Tuning)", render: renderFineTuning },
  { group: "Temel karşılaştırmalar", id: "clustering", label: "Kümeleme & Entegrasyon", render: renderClustering, ready: true },
  { group: "Temel karşılaştırmalar", id: "visual", label: "Görselleştirme", render: renderVisual, ready: true },
  { group: "Özgün analizler", id: "rep_similarity", label: "Temsil Uzayı Benzerliği", render: renderSimilarity, ready: true },
  { group: "Özgün analizler", id: "fusion", label: "Temsil Füzyonu", render: renderFusion, ready: true },
  { group: "Özgün analizler", id: "low_data", label: "Az Veri Testi", render: renderLowData, ready: true },
  { group: "Özgün analizler", id: "cross_condition", label: "Koşul Geçişi", render: renderCondition, ready: true },
  { group: "Özgün analizler", id: "bio_errors", label: "Hata Analizi", render: renderBio, ready: true },
  { group: "Özgün analizler", id: "significance", label: "İstatistiksel Anlamlılık", render: renderSignificance },
  { group: "Özgün analizler", id: "harmony_impact", label: "Harmony Etkisi", render: renderHarmony },
  { group: "Sonuçlar", id: "history", label: "Genel Özet & Geçmiş", render: renderHistory, ready: true },
];

function drawNav() {
  const nav = clear(document.getElementById("nav"));
  let group = null;
  TABS.forEach((t, i) => {
    if (t.group !== group) { group = t.group; nav.append(el("div", { class: "nav-group" }, group)); }
    const disabled = t.ready && !isReady();
    nav.append(el("button", {
      class: "nav-item" + (state.tab === t.id ? " active" : "") + (disabled ? " disabled" : ""),
      title: disabled ? "Önce bir veri seti hazırlayın" : "",
      onclick: () => navigate(t.id),
    }, el("span", { class: "num" }, i + 1), t.label));
  });
}

function navigate(tabId) {
  stopPrepPolling();
  destroyAllCharts();
  state.tab = tabId;
  location.hash = tabId;
  drawNav();
  const view = clear(document.getElementById("view"));
  const tab = TABS.find((t) => t.id === tabId) || TABS[0];
  try {
    tab.render(view);
  } catch (e) {
    console.error(e);
    view.append(el("div", { class: "notice bad" }, `Sayfa çizilemedi: ${e.message}`));
  }
  window.scrollTo({ top: 0 });
}

function refreshHeader() {
  const sel = clear(document.getElementById("ds-picker"));
  sel.append(el("option", { value: "" }, state.datasets.length ? "— veri seti seçin —" : "— henüz veri seti yok —"));
  for (const d of state.datasets) {
    const o = el("option", { value: d.id }, d.name);
    if (d.id === state.dsId) o.selected = true;
    sel.append(o);
  }
  const st = clear(document.getElementById("ds-status"));
  if (state.meta) st.append(statusBadge(state.meta.status));
  drawNav();
}

async function pollJobs() {
  try {
    const jobs = await api.jobs();
    const active = jobs.filter((j) => j.status === "running" || j.status === "queued");
    const ind = document.getElementById("jobs-indicator");
    ind.hidden = !active.length;
    if (active.length) {
      const run = active.find((j) => j.status === "running");
      ind.className = "badge info jobs-indicator";
      ind.textContent = `⟳ ${active.length} iş · ${run ? `${run.title} %${Math.round(run.progress * 100)}` : "sırada"}`;
    }
    // Keep dataset status fresh when a preparation finishes in the background.
    if (state.meta && ["preparing", "queued"].includes(state.meta.status) && state.tab !== "prep") {
      const before = state.meta.status;
      await refreshMeta();
      if (state.meta && state.meta.status !== before && state.meta.status === "ready") toast(`${state.meta.name} hazır`);
    }
  } catch { /* server restarting */ }
  setTimeout(pollJobs, 2500);
}

function setupTheme() {
  document.getElementById("theme-toggle").addEventListener("click", () => {
    const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = next;
    localStorage.setItem("theme", next);
    navigate(state.tab); // re-render charts with the new palette steps
  });
}

async function init() {
  setHooks({ navigate, refreshHeader });
  setupTheme();
  document.getElementById("ds-picker").addEventListener("change", async (e) => {
    await selectDataset(e.target.value || null);
    navigate(state.meta && state.meta.status === "ready" && state.tab !== "data" ? state.tab : state.meta?.status === "ready" ? "prep" : "data");
  });
  try {
    state.system = await api.system();
  } catch (e) {
    document.getElementById("view").append(el("div", { class: "notice bad" }, `Sunucuya bağlanılamadı: ${e.message}`));
    return;
  }
  const c = state.system.cuda;
  const badge = document.getElementById("device-badge");
  badge.textContent = c.available ? `GPU: ${c.device}` : "CPU modu (CUDA yok)";
  badge.className = "badge " + (c.available ? "good" : "");
  badge.title = `PyTorch ${c.torch || "?"}`;
  const runnable = Object.values(state.system.models).filter((m) => m.runnable).length;
  document.getElementById("sys-footer").append(
    el("div", {}, `Foundation model: ${runnable}/${Object.keys(state.system.models).length} çalıştırılabilir`),
    el("div", {}, `Harmony: ${state.system.packages.harmonypy ? "kurulu" : "kurulu değil"}`));

  await loadDatasets();
  if (state.dsId && !state.datasets.some((d) => d.id === state.dsId)) state.dsId = null;
  await refreshMeta();
  const hash = location.hash.replace("#", "");
  navigate(TABS.some((t) => t.id === hash) ? hash : (isReady() ? "prep" : "data"));
  window.addEventListener("hashchange", () => {
    const h = location.hash.replace("#", "");
    if (h !== state.tab && TABS.some((t) => t.id === h)) navigate(h);
  });
  pollJobs();
}

init();
