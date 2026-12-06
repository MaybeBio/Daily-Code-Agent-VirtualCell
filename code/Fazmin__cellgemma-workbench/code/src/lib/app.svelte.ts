import { api, on, errText, type DatasetInfo, type EngineStatus, type Settings, type RunProgress, type RunSummary, type ScreenInfo } from "./api";

type Toast = { id: number; text: string; tone: "info" | "error" | "ok" };
export type Theme = Settings["theme"];

const THEME_KEY = "cgw-theme";

class AppStore {
  engine = $state<EngineStatus>({
    state: "stopped",
    message: "",
    model: null,
    slots: 0,
    ctx_per_slot: 0,
    build: null,
    gpu: null,
    vram_used_mb: null,
    vram_total_mb: null,
  });
  settings = $state<Settings | null>(null);
  datasets = $state<DatasetInfo[]>([]);
  queue = $state<{ queued: number; running: number[] }>({ queued: 0, running: [] });
  /** live progress for running runs */
  progress = $state<Record<number, RunProgress>>({});
  recent = $state<RunSummary[]>([]);
  activeScreens = $state<ScreenInfo[]>([]);
  toasts = $state<Toast[]>([]);
  paletteOpen = $state(false);
  /** the theme actually shown */
  resolvedTheme = $state<"light" | "dark">("dark");
  private seq = 0;
  private started = false;
  private media = typeof window !== "undefined" ? matchMedia("(prefers-color-scheme: dark)") : null;

  async init() {
    if (this.started) return;
    this.started = true;
    on<EngineStatus>("engine-status", (s) => (this.engine = s));
    on<RunProgress>("run-progress", (p) => {
      this.progress[p.id] = p;
    });
    on<{ id: number }>("run-finished", (p) => {
      delete this.progress[p.id];
      this.refreshQueue();
      this.refreshRecent();
    });
    on("run-started", () => {
      this.refreshQueue();
      this.refreshRecent();
    });
    this.media?.addEventListener("change", () => {
      if (this.settings?.theme === "system") this.applyTheme("system");
    });
    this.settings = await api.getSettings();
    this.applyTheme(this.settings.theme);
    await Promise.all([this.refreshEngine(), this.refreshDatasets(), this.refreshQueue(), this.refreshRecent()]);
    setInterval(() => this.refreshEngine(), 5000);
  }

  async refreshEngine() {
    try {
      this.engine = await api.engineStatus();
    } catch {}
  }

  async refreshDatasets() {
    try {
      this.datasets = await api.listDatasets();
    } catch (e) {
      this.toast(errText(e), "error");
    }
  }

  async refreshQueue() {
    try {
      this.queue = await api.queueStatus();
    } catch {}
  }

  async refreshRecent() {
    try {
      const [runs, screens] = await Promise.all([api.listRuns({ limit: 6 }), api.listScreens()]);
      this.recent = runs.runs;
      this.activeScreens = screens.filter((s) => s.status === "active" && s.done + s.failed + s.cancelled < s.total);
    } catch {}
  }

  async saveSettings(s: Settings) {
    await api.saveSettings(s);
    this.settings = s;
    this.applyTheme(s.theme);
  }

  applyTheme(theme: Theme) {
    const resolved = theme === "system" ? (this.media?.matches ? "dark" : "light") : theme;
    this.resolvedTheme = resolved;
    document.documentElement.dataset.theme = resolved;
    try {
      localStorage.setItem(THEME_KEY, resolved);
    } catch {}
  }

  /** Persist a theme choice immediately. */
  async setTheme(theme: Theme) {
    const saved = await api.getSettings();
    await this.saveSettings({ ...saved, theme });
  }

  /** Flip between light and dark. */
  toggleTheme() {
    return this.setTheme(this.resolvedTheme === "dark" ? "light" : "dark");
  }

  toast(text: string, tone: Toast["tone"] = "info") {
    const id = ++this.seq;
    this.toasts.push({ id, text, tone });
    setTimeout(() => (this.toasts = this.toasts.filter((t) => t.id !== id)), tone === "error" ? 7000 : 3500);
  }

  datasetTitle(name: string) {
    return this.datasets.find((d) => d.name === name)?.title ?? name;
  }
}

export const app = new AppStore();
