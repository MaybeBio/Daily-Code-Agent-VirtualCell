<script lang="ts">
  import { onMount } from "svelte";
  import { open, save } from "@tauri-apps/plugin-dialog";
  import { openPath } from "@tauri-apps/plugin-opener";
  import { goto } from "$app/navigation";
  import { api, errText, type Settings } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { fmtBytes } from "$lib/format";
  import Icon from "$lib/components/Icon.svelte";

  let s = $state<Settings | null>(null);
  let info = $state<{ version: string; data_dir: string; llama_build: string } | null>(null);
  let modelBytes = $state<number | null>(null);
  let logs = $state<string[]>([]);
  let showLogs = $state(false);
  let busy = $state(false);
  let dirty = $state(false);

  onMount(async () => {
    s = structuredClone(await api.getSettings());
    info = await api.appInfo();
    modelBytes = (await api.setupStatus()).model_bytes;
  });

  const touch = () => (dirty = true);

  async function saveAll(restart = false) {
    if (!s) return;
    busy = true;
    try {
      const saved = await api.getSettings();
      await app.saveSettings({ ...($state.snapshot(s) as Settings), theme: saved.theme });
      dirty = false;
      if (restart) await api.engineStart();
      app.toast(restart ? "Saved and restarted the engine" : "Settings saved", "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    } finally {
      busy = false;
    }
  }

  async function engine(action: "start" | "stop") {
    busy = true;
    try {
      if (action === "start") await api.engineStart();
      else await api.engineStop();
    } catch (e) {
      app.toast(errText(e), "error");
    } finally {
      busy = false;
      app.refreshEngine();
    }
  }

  async function pick(kind: "server" | "model") {
    if (!s) return;
    const f = await open(
      kind === "server"
        ? { title: "Locate llama-server.exe", filters: [{ name: "llama-server", extensions: ["exe"] }] }
        : { title: "Locate a CellGemma GGUF", filters: [{ name: "GGUF model", extensions: ["gguf"] }] },
    );
    if (typeof f !== "string") return;
    if (kind === "model") {
      try {
        modelBytes = await api.checkModel(f);
      } catch (e) {
        app.toast(errText(e), "error");
        return;
      }
      s.model_path = f;
    } else s.server_path = f;
    touch();
  }

  async function backup() {
    const path = await save({
      defaultPath: `cellgemma-workbench-backup-${new Date().toISOString().slice(0, 10)}.db`,
      filters: [{ name: "SQLite", extensions: ["db"] }],
    });
    if (!path) return;
    try {
      await api.backupDatabase(path);
      app.toast(`Backed up to ${path}`, "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  async function reimport() {
    const d = await open({ directory: true, title: "Folder with CellGemma support files" });
    if (typeof d !== "string") return;
    try {
      const r = await api.importAssets(d);
      await app.refreshDatasets();
      app.toast(`Imported ${r.datasets} decoders and ${r.controls} control cells`, "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  async function loadLogs() {
    logs = await api.engineLogs();
    showLogs = true;
  }

  function resetSampling() {
    if (!s) return;
    s.defaults = { ...s.defaults, temperature: 0.7, top_k: 64, top_p: 0.95, max_tokens: 8192 };
    touch();
  }

  const stateLabel: Record<string, string> = { ready: "Running", starting: "Loading model", stopped: "Stopped", error: "Error" };
  const themes = [
    { v: "light", label: "Light" },
    { v: "dark", label: "Dark" },
    { v: "system", label: "Match system" },
  ] as const;
</script>

{#snippet themePreview(kind: "light" | "dark")}
  {@const bg = kind === "dark" ? "#101418" : "#eef1f3"}
  {@const panel = kind === "dark" ? "#171d22" : "#fbfcfd"}
  {@const line = kind === "dark" ? "#36414a" : "#dbe0e4"}
  {@const ink = kind === "dark" ? "#36414a" : "#d3d9de"}
  <svg viewBox="0 0 120 72" class="h-full w-full" aria-hidden="true">
    <rect width="120" height="72" fill={bg} />
    <rect x="6" y="10" width="22" height="4" rx="2" fill={ink} />
    <rect x="6" y="20" width="18" height="3" rx="1.5" fill={ink} />
    <rect x="6" y="27" width="20" height="3" rx="1.5" fill={ink} />
    <rect x="34" y="6" width="80" height="60" rx="5" fill={panel} stroke={line} />
    <rect x="42" y="16" width="30" height="4" rx="2" fill={ink} />
    {#each [0, 1, 2, 3] as i}
      <rect x={74 - (22 - i * 5)} y={30 + i * 8} width={22 - i * 5} height="3" rx="1.5" fill={kind === "dark" ? "#db8530" : "#d97706"} />
      <rect x={78} y={30 + i * 8} width={26 - i * 6} height="3" rx="1.5" fill={kind === "dark" ? "#5b8def" : "#2563eb"} />
    {/each}
  </svg>
{/snippet}

<div class="min-h-0 flex-1 overflow-y-auto">
  <div class="mx-auto max-w-[780px] px-10 pt-8 pb-28">
    <h1 class="title-serif mb-8 text-[34px]">Settings</h1>
    {#if s}
      <!-- Appearance -->
      <section>
        <h2 class="h-title text-[15px]">Appearance</h2>
        <p class="mt-1 text-[12.5px] text-ink-3">Also in the title bar, or press <span class="kbd">Ctrl Shift L</span> to switch.</p>
        <div class="mt-4 grid grid-cols-3 gap-3" role="radiogroup" aria-label="Theme">
          {#each themes as t}
            {@const selected = app.settings?.theme === t.v}
            <button
              role="radio"
              aria-checked={selected}
              class="group overflow-hidden rounded-[10px] border text-left transition-colors {selected ? 'border-ink ring-2 ring-ink/15' : 'border-line hover:border-line-strong'}"
              onclick={() => app.setTheme(t.v)}
            >
              <div class="relative aspect-[5/3] border-b border-line">
                {#if t.v === "system"}
                  <div class="absolute inset-0 [clip-path:polygon(0_0,100%_0,0_100%)]">{@render themePreview("light")}</div>
                  <div class="absolute inset-0 [clip-path:polygon(100%_0,100%_100%,0_100%)]">{@render themePreview("dark")}</div>
                {:else}
                  {@render themePreview(t.v)}
                {/if}
              </div>
              <div class="flex items-center gap-2 px-3 py-2 text-[12.5px]">
                <Icon name={t.v === "light" ? "sun" : t.v === "dark" ? "moon" : "monitor"} size={13} class="text-ink-3" />
                <span class={selected ? "font-medium text-ink" : "text-ink-2"}>{t.label}</span>
              </div>
            </button>
          {/each}
        </div>
      </section>

      <!-- Engine -->
      <section class="mt-10">
        <h2 class="h-title text-[15px]">Engine</h2>
        <div class="mt-4 overflow-hidden rounded-[10px] border border-line">
          <div class="flex items-center gap-3 px-4 py-3.5">
            <span class="dot {app.engine.state === 'ready' ? 'bg-ok' : app.engine.state === 'error' ? 'bg-danger' : app.engine.state === 'starting' ? 'bg-down animate-pulse' : 'bg-ink-3'}"></span>
            <div class="min-w-0 flex-1">
              <div class="font-medium">
                {stateLabel[app.engine.state]}
                {#if app.engine.build}<span class="ml-1 font-normal text-ink-3">llama.cpp {app.engine.build}</span>{/if}
              </div>
              <div class="truncate text-[12px] text-ink-3">
                {#if app.engine.gpu}{app.engine.gpu}, {((app.engine.vram_used_mb ?? 0) / 1024).toFixed(1)} of {((app.engine.vram_total_mb ?? 0) / 1024).toFixed(0)} GB in use{:else}{app.engine.message}{/if}
              </div>
            </div>
            {#if app.engine.state === "ready" || app.engine.state === "starting"}
              <button class="btn btn-quiet btn-sm" disabled={busy} onclick={() => engine("stop")}><Icon name="stop" size={10} /> Stop</button>
              <button class="btn btn-quiet btn-sm" disabled={busy} onclick={() => engine("start")}><Icon name="retry" size={13} /> Restart</button>
            {:else}
              <button class="btn btn-primary btn-sm" disabled={busy} onclick={() => engine("start")}><Icon name="play" size={11} /> Start</button>
            {/if}
            <button class="btn btn-ghost btn-sm" onclick={loadLogs}>Logs</button>
          </div>
          {#each [["Parallel predictions", "More slots raise screen throughput and use more GPU memory."], ["Context per prediction", "About 6,000 prompt tokens plus up to 8,192 generated."], ["GPU layers", "999 keeps the whole model on the GPU."]] as [label, hint], i}
            <div class="flex items-center gap-4 border-t border-line px-4 py-3">
              <div class="min-w-0 flex-1">
                <div class="text-[13px]">{label}</div>
                <div class="text-[12px] text-ink-3">{hint}</div>
              </div>
              <div class="w-44">
                {#if i === 0}
                  <select class="field num" bind:value={s.parallel_slots} onchange={touch} aria-label={label}>
                    {#each [1, 2, 4, 6, 8] as n}<option value={n}>{n}</option>{/each}
                  </select>
                {:else if i === 1}
                  <select class="field num" bind:value={s.ctx_per_slot} onchange={touch} aria-label={label}>
                    <option value={16384}>16,384 tokens</option>
                    <option value={12288}>12,288 tokens</option>
                  </select>
                {:else}
                  <input class="field num" type="number" min="0" max="999" bind:value={s.gpu_layers} oninput={touch} aria-label={label} />
                {/if}
              </div>
            </div>
          {/each}
          <label class="flex items-center gap-4 border-t border-line px-4 py-3">
            <div class="min-w-0 flex-1 text-[13px]">Start the engine when the app opens</div>
            <input type="checkbox" class="size-4 accent-[var(--c-accent)]" bind:checked={s.autostart_engine} onchange={touch} />
          </label>
        </div>
      </section>

      <!-- Model -->
      <section class="mt-10">
        <div class="flex items-baseline justify-between">
          <h2 class="h-title text-[15px]">Model</h2>
          <button class="text-[12.5px] text-ink-3 hover:text-ink" onclick={() => goto("/install")}>Install or repair</button>
        </div>
        <div class="mt-4 overflow-hidden rounded-[10px] border border-line">
          <div class="flex items-center gap-4 px-4 py-3">
            <Icon name="layers" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[13px]">CellGemma E4B, Q8_0 with BF16 feed-forward output <span class="text-ink-3">{fmtBytes(modelBytes)}</span></div>
              <div class="truncate text-[12px] text-ink-3" title={s.model_path ?? ""}>{s.model_path ?? "Not installed"}</div>
            </div>
            <button class="btn btn-quiet btn-sm" onclick={() => pick("model")}>Change</button>
          </div>
          <div class="flex items-center gap-4 border-t border-line px-4 py-3">
            <Icon name="bolt" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[13px]">llama-server</div>
              <div class="truncate text-[12px] text-ink-3" title={s.server_path ?? ""}>{s.server_path ?? "Not installed"}</div>
            </div>
            <button class="btn btn-quiet btn-sm" onclick={() => pick("server")}>Change</button>
          </div>
        </div>
      </section>

      <!-- Sampling -->
      <section class="mt-10">
        <div class="flex items-baseline justify-between">
          <h2 class="h-title text-[15px]">Sampling defaults</h2>
          <button class="text-[12.5px] text-ink-3 hover:text-ink" onclick={resetSampling}>Reset to model card values</button>
        </div>
        <div class="mt-4 grid grid-cols-4 gap-3 rounded-[10px] border border-line p-4">
          <div><label class="label" for="temp">Temperature</label><input id="temp" class="field num" type="number" step="0.05" min="0" max="2" bind:value={s.defaults.temperature} oninput={touch} /></div>
          <div><label class="label" for="topk">Top-k</label><input id="topk" class="field num" type="number" min="0" bind:value={s.defaults.top_k} oninput={touch} /></div>
          <div><label class="label" for="topp">Top-p</label><input id="topp" class="field num" type="number" step="0.01" min="0" max="1" bind:value={s.defaults.top_p} oninput={touch} /></div>
          <div><label class="label" for="mt">Max tokens</label><input id="mt" class="field num" type="number" min="64" max="8192" step="64" bind:value={s.defaults.max_tokens} oninput={touch} /></div>
          <p class="col-span-4 text-[12px] text-ink-3">
            The model card evaluates CellGemma at temperature 0.7 with up to 8,192 new tokens; top-k 64 and top-p 0.95 come
            from its generation config. Changing them departs from the benchmarked setup.
          </p>
        </div>
      </section>

      <!-- Data -->
      <section class="mt-10">
        <h2 class="h-title text-[15px]">Data</h2>
        <div class="mt-4 overflow-hidden rounded-[10px] border border-line">
          <div class="flex items-center gap-4 px-4 py-3">
            <Icon name="folder" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[13px]">Library</div>
              <div class="truncate text-[12px] text-ink-3">{info?.data_dir}</div>
            </div>
            <button class="btn btn-quiet btn-sm" onclick={() => info && openPath(info.data_dir)}>Open</button>
            <button class="btn btn-quiet btn-sm" onclick={backup}>Back up</button>
          </div>
          <div class="flex items-center gap-4 border-t border-line px-4 py-3">
            <Icon name="dna" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[13px]">Support files</div>
              <div class="text-[12px] text-ink-3">Re-import decoders, control cells and the gene knowledge graph from a folder.</div>
            </div>
            <button class="btn btn-quiet btn-sm" onclick={reimport}>Re-import</button>
          </div>
        </div>
      </section>

      <!-- About -->
      <section class="mt-10">
        <h2 class="h-title text-[15px]">About</h2>
        <div class="mt-3 max-w-[66ch] space-y-2 text-[12.5px] text-ink-2">
          <p>CellGemma Workbench {info?.version}. Runs google/cellgemma-e4b locally with llama.cpp {info?.llama_build}.</p>
          <p>
            CellGemma is released by Google DeepMind under the Apache 2.0 license. Its predictions are research hypotheses that
            need laboratory validation and must not be used for clinical diagnosis or treatment decisions. This app is
            independent and not affiliated with Google.
          </p>
        </div>
      </section>
    {/if}
  </div>
</div>

{#if dirty}
  <div class="fixed bottom-6 left-1/2 z-30 flex -translate-x-1/2 items-center gap-2 rounded-xl border border-line-strong bg-raised p-1.5 pl-4 shadow-[var(--shadow-pop)]">
    <span class="pr-2 text-[12.5px] text-ink-2">Unsaved changes</span>
    <button class="btn btn-quiet btn-sm" disabled={busy} onclick={() => saveAll(false)}>Save</button>
    <button class="btn btn-primary btn-sm" disabled={busy} onclick={() => saveAll(true)}>Save and restart engine</button>
  </div>
{/if}

{#if showLogs}
  <div class="fixed inset-0 z-40 flex justify-end bg-black/30" role="presentation" onclick={() => (showLogs = false)}>
    <div class="flex h-full w-[760px] flex-col border-l border-line bg-surface shadow-[var(--shadow-pop)]" role="dialog" aria-modal="true" aria-label="Engine logs" tabindex="-1" onclick={(e) => e.stopPropagation()} onkeydown={(e) => e.key === "Escape" && (showLogs = false)}>
      <div class="flex h-11 items-center justify-between border-b border-line px-5">
        <h2 class="font-semibold">Engine logs</h2>
        <div class="flex gap-1">
          <button class="btn btn-ghost btn-sm" onclick={loadLogs}><Icon name="retry" size={13} /> Refresh</button>
          <button class="btn btn-ghost btn-sm btn-icon" aria-label="Close" onclick={() => (showLogs = false)}><Icon name="x" size={14} /></button>
        </div>
      </div>
      <pre class="flex-1 overflow-auto px-5 py-4 font-mono text-[11px] leading-relaxed whitespace-pre-wrap text-ink-2">{logs.join("\n") || "No output yet."}</pre>
    </div>
  </div>
{/if}
