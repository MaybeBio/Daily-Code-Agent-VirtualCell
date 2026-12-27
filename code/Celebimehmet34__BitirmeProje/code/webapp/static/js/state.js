// Shared application state + navigation hooks (set by app.js).
import { api } from "./api.js";

export const state = {
  system: null,
  datasets: [],
  dsId: localStorage.getItem("dsId") || null,
  meta: null,
  tab: "data",
  pendingResult: null, // {analysis, id} to open after navigation
  jobs: {}, // analysis key -> running job object (keeps panels alive across tab switches)
};

const hooks = { navigate: null, refreshHeader: null };
export function setHooks(h) { Object.assign(hooks, h); }

export function navigate(tab, opts) { hooks.navigate && hooks.navigate(tab, opts); }

export async function loadDatasets() {
  state.datasets = await api.datasets();
  hooks.refreshHeader && hooks.refreshHeader();
  return state.datasets;
}

export async function selectDataset(id) {
  state.dsId = id;
  if (id) localStorage.setItem("dsId", id); else localStorage.removeItem("dsId");
  await refreshMeta();
}

export async function refreshMeta() {
  if (!state.dsId) { state.meta = null; hooks.refreshHeader && hooks.refreshHeader(); return null; }
  try {
    state.meta = await api.dataset(state.dsId);
  } catch {
    state.meta = null;
    state.dsId = null;
    localStorage.removeItem("dsId");
  }
  hooks.refreshHeader && hooks.refreshHeader();
  return state.meta;
}

export function isReady() { return state.meta && state.meta.status === "ready"; }
