import { invoke } from "@tauri-apps/api/core";
import { listen, type UnlistenFn } from "@tauri-apps/api/event";

// ───────────── types (mirror src-tauri) ─────────────

export interface GenParams {
  temperature: number;
  top_k: number;
  top_p: number;
  max_tokens: number;
  replicates: number;
  seed: number | null;
}

export interface Settings {
  server_path: string | null;
  model_path: string | null;
  storage_dir: string | null;
  parallel_slots: number;
  ctx_per_slot: number;
  gpu_layers: number;
  autostart_engine: boolean;
  defaults: GenParams;
  theme: "system" | "light" | "dark";
}

export interface SetupStatus {
  assets_ready: boolean;
  server_ok: boolean;
  model_ok: boolean;
  model_bytes: number | null;
  installing: boolean;
  settings: Settings;
}

export type Flavor = "cuda13" | "cuda12" | "vulkan" | "cpu";

export interface SystemCheck {
  gpu: { name: string; driver: string; vram_mb: number } | null;
  flavor: Flavor;
  flavors: [Flavor, string][];
  storage_dir: string;
  free_bytes: number | null;
  download_bytes: number;
  required_bytes: number;
  warnings: string[];
  have_engine: boolean;
  have_weights: boolean;
  have_model: boolean;
  have_library: boolean;
  model_revision: string;
}

export interface StepEvent {
  step: "engine" | "weights" | "library" | "convert" | "verify" | "cleanup";
  state: "active" | "done" | "skipped" | "error";
  message: string;
  done: number;
  total: number;
  rate: number;
}

export interface EngineStatus {
  state: "stopped" | "starting" | "ready" | "error";
  message: string;
  model: string | null;
  slots: number;
  ctx_per_slot: number;
  build: string | null;
  gpu: string | null;
  vram_used_mb: number | null;
  vram_total_mb: number | null;
}

export interface DatasetInfo {
  name: string;
  category: "small_molecule" | "genetic" | "cytokine" | "clinical";
  title: string;
  description: string;
  gene_count: number;
  n_controls: number;
  n_builtin: number;
}

export interface ControlInfo {
  id: number;
  dataset: string;
  label: string;
  source: "builtin" | "imported";
  cell_line: string | null;
  cell_id: string | null;
  n_expressed: number;
  created_at: string;
}

export interface GeneHit {
  symbol: string;
  n_edges: number;
  preview: string;
}

export type PertSpec =
  | { kind: "drug"; name: string; smiles: string; concentration: string; unit: string }
  | { kind: "knockdown"; gene: string }
  | { kind: "cytokine"; gene: string }
  | { kind: "clinical"; name: string }
  | { kind: "combo"; items: PertSpec[] }
  | { kind: "custom"; label: string; text: string };

export type PertKind = PertSpec["kind"];

export interface PromptPreview {
  kind: string;
  label: string;
  pert_text: string;
  prompt: string;
  source_genes: number;
  mean_genes: number;
  approx_tokens: number;
}

export interface GeneCall {
  gene: string;
  direction: 1 | -1;
  rank: number;
  support: number;
  residual: number;
  pred_expr: number;
  lfc: number;
}

export type RunStatus = "queued" | "running" | "done" | "failed" | "cancelled";

export interface RunSummary {
  id: number;
  screen_id: number | null;
  dataset: string;
  control_id: number;
  control_label: string;
  kind: PertKind;
  label: string;
  status: RunStatus;
  starred: boolean;
  n_up: number | null;
  n_down: number | null;
  n_tokens: number | null;
  duration_ms: number | null;
  replicates: number;
  error: string | null;
  created_at: string;
  finished_at: string | null;
  tags: string[];
}

export interface RunDetail {
  summary: RunSummary;
  spec: PertSpec;
  pert_text: string;
  params: GenParams;
  notes: string;
  engine: string | null;
  raw_output: string[];
  calls: GeneCall[];
  started_at: string | null;
}

export interface RunFilter {
  text?: string;
  dataset?: string;
  kind?: string;
  status?: string;
  starred?: boolean;
  tag?: string;
  include_screens?: boolean;
  limit?: number;
  offset?: number;
}

export interface ScreenInfo {
  id: number;
  name: string;
  dataset: string;
  control_id: number;
  control_label: string;
  target_gene: string | null;
  params: GenParams;
  status: "active" | "paused" | "cancelled";
  created_at: string;
  total: number;
  queued: number;
  running: number;
  done: number;
  failed: number;
  cancelled: number;
  avg_duration_ms: number | null;
}

export interface ScreenRow {
  run_id: number;
  label: string;
  status: RunStatus;
  n_up: number | null;
  n_down: number | null;
  error: string | null;
  target_lfc: number | null;
  target_direction: 1 | -1 | null;
  target_rank: number | null;
  target_support: number | null;
}

export interface ScreenDetail {
  info: ScreenInfo;
  rows: ScreenRow[];
  heatmap: { genes: string[]; run_ids: number[]; values: number[] };
}

export interface ComparePoint {
  gene: string;
  lfc_a: number;
  lfc_b: number;
  dir_a: -1 | 0 | 1;
  dir_b: -1 | 0 | 1;
  rank_a: number | null;
  rank_b: number | null;
}

export interface CompareResult {
  a: RunSummary;
  b: RunSummary;
  points: ComparePoint[];
  pearson: number | null;
  spearman: number | null;
  jaccard_up: number;
  jaccard_down: number;
  top100_overlap: number;
  shared_genes: number;
}

export interface RunProgress {
  id: number;
  screen_id: number | null;
  tokens: number;
  max_tokens: number;
  elapsed_ms: number;
  delta: string;
  /** UTF-16 offset of `delta` in the run's partial text */
  offset: number;
}

export interface RunFinished {
  id: number;
  screen_id: number | null;
  status: RunStatus;
}


// ───────────── commands ─────────────

export const api = {
  appInfo: () => invoke<{ version: string; data_dir: string; llama_build: string }>("app_info"),
  getSettings: () => invoke<Settings>("get_settings"),
  saveSettings: (settings: Settings) => invoke<void>("save_settings", { settings }),
  setupStatus: () => invoke<SetupStatus>("setup_status"),
  systemCheck: (storageDir?: string) => invoke<SystemCheck>("system_check", { storageDir: storageDir ?? null }),
  startInstall: (options: { storage_dir: string; flavor: Flavor; keep_weights: boolean }) =>
    invoke<void>("start_install", { options }),
  cancelInstall: () => invoke<void>("cancel_install"),
  defaultStorageDir: () => invoke<string>("default_storage_dir"),
  importAssets: (dir: string) =>
    invoke<{ datasets: number; controls: number; genes: number }>("import_assets", { dir }),
  checkModel: (path: string) => invoke<number>("check_model", { path }),
  backupDatabase: (path: string) => invoke<void>("backup_database", { path }),

  engineStatus: () => invoke<EngineStatus>("engine_status"),
  engineStart: () => invoke<void>("engine_start"),
  engineStop: () => invoke<void>("engine_stop"),
  engineLogs: () => invoke<string[]>("engine_logs"),

  listDatasets: () => invoke<DatasetInfo[]>("list_datasets"),
  listControls: (dataset: string) => invoke<ControlInfo[]>("list_controls", { dataset }),
  importControl: (dataset: string, path: string, label: string, normalized: boolean) =>
    invoke<{ id: number; matched_genes: number; expressed_genes: number }>("import_control", {
      dataset,
      path,
      label,
      normalized,
    }),
  deleteControl: (id: number) => invoke<void>("delete_control", { id }),
  searchGenes: (query: string, limit = 12) => invoke<GeneHit[]>("search_genes", { query, limit }),
  geneKg: (symbol: string) => invoke<string | null>("gene_kg", { symbol }),

  previewPrompt: (dataset: string, controlId: number, spec: PertSpec) =>
    invoke<PromptPreview>("preview_prompt", { dataset, controlId, spec }),
  createRun: (req: { dataset: string; control_id: number; spec: PertSpec; params: GenParams }) =>
    invoke<number>("create_run", { req }),
  cancelRun: (id: number) => invoke<void>("cancel_run", { id }),
  retryRun: (id: number) => invoke<void>("retry_run", { id }),
  deleteRuns: (ids: number[]) => invoke<void>("delete_runs", { ids }),
  listRuns: (filter: RunFilter) => invoke<{ total: number; runs: RunSummary[] }>("list_runs", { filter }),
  getRun: (id: number) => invoke<RunDetail>("get_run", { id }),
  updateRun: (id: number, patch: { starred?: boolean; notes?: string; tags?: string[] }) =>
    invoke<void>("update_run", { id, starred: patch.starred, notes: patch.notes, tags: patch.tags }),
  listTags: () => invoke<string[]>("list_tags"),
  runPartial: (id: number) => invoke<string>("run_partial", { id }),
  queueStatus: () => invoke<{ queued: number; running: number[] }>("queue_status"),

  parseScreenInput: (kind: string, text: string, concentration: string, unit: string) =>
    invoke<{ items: PertSpec[]; errors: string[] }>("parse_screen_input", { kind, text, concentration, unit }),
  createScreen: (req: {
    name: string;
    dataset: string;
    control_id: number;
    target_gene: string | null;
    params: GenParams;
    items: PertSpec[];
  }) => invoke<number>("create_screen", { req }),
  listScreens: () => invoke<ScreenInfo[]>("list_screens"),
  getScreen: (id: number) => invoke<ScreenDetail>("get_screen", { id }),
  setScreenStatus: (id: number, status: ScreenInfo["status"]) => invoke<void>("set_screen_status", { id, status }),
  deleteScreen: (id: number) => invoke<void>("delete_screen", { id }),

  compareRuns: (a: number, b: number) => invoke<CompareResult>("compare_runs", { a, b }),
  exportRun: (id: number, path: string, format: "csv" | "json") => invoke<void>("export_run", { id, path, format }),
  exportScreen: (id: number, path: string, kind: "long" | "summary") =>
    invoke<void>("export_screen", { id, path, kind }),
  exportCompare: (a: number, b: number, path: string) => invoke<void>("export_compare", { a, b, path }),
};

// ───────────── events ─────────────

export function on<T>(event: string, cb: (payload: T) => void): () => void {
  let un: UnlistenFn | undefined;
  let dead = false;
  listen<T>(event, (e) => cb(e.payload)).then((u) => {
    if (dead) u();
    else un = u;
  });
  return () => {
    dead = true;
    un?.();
  };
}

export function errText(e: unknown): string {
  if (typeof e === "string") return e;
  if (e instanceof Error) return e.message;
  return JSON.stringify(e);
}
