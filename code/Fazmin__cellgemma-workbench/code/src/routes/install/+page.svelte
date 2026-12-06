<script lang="ts">
  import { onMount } from "svelte";
  import { open } from "@tauri-apps/plugin-dialog";
  import { goto } from "$app/navigation";
  import { api, on, errText, type Flavor, type StepEvent, type SystemCheck } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { fmtDuration } from "$lib/format";
  import BrandMark from "$lib/components/BrandMark.svelte";
  import Icon from "$lib/components/Icon.svelte";
  import StatusIcon from "$lib/components/StatusIcon.svelte";

  type Phase = "ready" | "running" | "done" | "failed";

  const STEPS: { key: StepEvent["step"]; title: string; detail: string }[] = [
    { key: "engine", title: "Inference engine", detail: "llama.cpp build b12900, matched to your GPU" },
    { key: "weights", title: "Model weights", detail: "google/cellgemma-e4b from Hugging Face, checksum-verified" },
    { key: "library", title: "Library", detail: "13 decoders, 200 control cells, 19,881 gene descriptions" },
    { key: "convert", title: "Convert to GGUF", detail: "Native Q8_0 conversion, verified byte-identical to the reference" },
    { key: "verify", title: "Self-test", detail: "Load on the GPU, check gene tokens, run a test prediction" },
    { key: "cleanup", title: "Clean up", detail: "Remove the 15.5 GB of source weights" },
  ];

  let check = $state<SystemCheck | null>(null);
  let flavor = $state<Flavor>("cuda13");
  let storage = $state("");
  let keepWeights = $state(false);
  let phase = $state<Phase>("ready");
  let error = $state("");
  let steps = $state<Record<string, StepEvent>>({});
  let started = $state(0);
  let now = $state(Date.now());
  $effect(() => {
    if (phase !== "running") return;
    if (!started) started = Date.now();
    const t = setInterval(() => (now = Date.now()), 1000);
    return () => clearInterval(t);
  });

  async function refresh(dir?: string) {
    try {
      check = await api.systemCheck(dir);
      storage = check.storage_dir;
      if (!dir) flavor = check.flavor;
    } catch (e) {
      error = errText(e);
    }
  }

  onMount(() => {
    refresh();
    api.setupStatus().then((s) => {
      if (s.installing) phase = "running";
    });
    const a = on<StepEvent>("install-step", (e) => {
      steps[e.step] = e;
      if (phase !== "running") phase = "running";
    });
    const b = on<{ ok: boolean; error?: string }>("install-finished", async (r) => {
      if (r.ok) {
        phase = "done";
        refresh(storage);
        await Promise.all([app.refreshDatasets(), app.refreshEngine(), app.refreshRecent()]);
        app.settings = await api.getSettings();
      } else {
        phase = "failed";
        error = r.error ?? "Installation failed";
      }
    });
    return () => {
      a();
      b();
    };
  });

  async function chooseFolder() {
    const d = await open({ directory: true, title: "Where should CellGemma Workbench keep the engine and model?" });
    if (typeof d === "string") await refresh(d);
  }

  async function install() {
    error = "";
    steps = {};
    phase = "running";
    started = Date.now();
    try {
      await api.startInstall({ storage_dir: storage, flavor, keep_weights: keepWeights });
    } catch (e) {
      phase = "failed";
      error = errText(e);
    }
  }

  const gb = (b: number | null | undefined) => (b == null ? "–" : `${(b / 1e9).toFixed(b >= 1e10 ? 0 : 1)} GB`);
  const mb = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(2)} GB` : `${(b / 1e6).toFixed(0)} MB`);
  const stepState = (k: string): string => steps[k]?.state ?? (phase === "running" ? "pending" : "idle");
  const tight = $derived(!!check && check.free_bytes != null && check.free_bytes < check.required_bytes);
  const flavorLabel = $derived(check?.flavors.find(([f]) => f === flavor)?.[1] ?? flavor);
</script>

<div class="flex h-full flex-col">

  <div class="min-h-0 flex-1 overflow-y-auto">
    <div class="mx-auto grid max-w-[1080px] grid-cols-[400px_1fr] gap-12 px-10 pt-6 pb-16">
      <!-- Left: what will happen on this computer -->
      <section>
        <BrandMark size={40} />
        <h1 class="title-serif mt-5 text-[40px]">Set up your bench</h1>
        <p class="mt-2 text-[14px] leading-relaxed text-ink-2">
          Predict how cells respond to drugs, knockdowns and cytokines with Google DeepMind's CellGemma, running
          entirely on your own GPU. One install sets up the engine and the model.
        </p>

        <div class="mt-7 overflow-hidden rounded-[10px] border border-line bg-surface">
          <div class="flex items-center gap-3 border-b border-line px-4 py-3">
            <Icon name="gpu" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[12px] text-ink-3">Graphics</div>
              <div class="truncate font-medium">
                {#if check?.gpu}{check.gpu.name}, {(check.gpu.vram_mb / 1024).toFixed(0)} GB{:else if check}No NVIDIA GPU found{:else}Checking…{/if}
              </div>
            </div>
          </div>
          <div class="flex items-center gap-3 border-b border-line px-4 py-3">
            <Icon name="bolt" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[12px] text-ink-3">Engine, llama.cpp b12900</div>
              <select class="field mt-1" bind:value={flavor} disabled={phase === "running"} aria-label="Engine build">
                {#each check?.flavors ?? [] as [f, label]}
                  <option value={f}>{label}{f === check?.flavor ? ", recommended" : ""}</option>
                {/each}
              </select>
            </div>
          </div>
          <div class="flex items-center gap-3 border-b border-line px-4 py-3">
            <Icon name="drive" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[12px] text-ink-3">Location, {gb(check?.free_bytes)} free</div>
              <div class="truncate font-medium" title={storage}>{storage || "…"}</div>
            </div>
            <button class="btn btn-quiet btn-sm" disabled={phase === "running"} onclick={chooseFolder}>Change</button>
          </div>
          <div class="flex items-center gap-3 px-4 py-3">
            <Icon name="download" class="text-ink-3" />
            <div class="min-w-0 flex-1">
              <div class="text-[12px] text-ink-3">Download</div>
              <div class="font-medium">
                {#if check}
                  {check.download_bytes > 0 ? `${gb(check.download_bytes)}, needs ${gb(check.required_bytes)} free while installing` : "Everything is already downloaded"}
                {:else}…{/if}
              </div>
            </div>
          </div>
        </div>

        <label class="mt-4 flex items-start gap-2.5 text-[13px]">
          <input type="checkbox" class="mt-0.5 size-4 accent-[var(--c-accent)]" bind:checked={keepWeights} disabled={phase === "running"} />
          <span>
            Keep the original weights after converting
            <span class="block text-[12px] text-ink-3">Uses 15.5 GB more disk; only needed to re-convert later.</span>
          </span>
        </label>

        {#each check?.warnings ?? [] as w}
          <div class="mt-4 flex gap-2 rounded-lg border border-down/40 bg-down-soft px-3 py-2.5 text-[12.5px] text-ink">
            <Icon name="info" size={15} class="mt-px text-down" />{w}
          </div>
        {/each}

        <div class="mt-6 flex items-center gap-3">
          {#if phase === "done"}
            <button class="btn btn-primary h-10 px-5 text-[14px]" onclick={() => goto("/")}>
              Open workbench <Icon name="arrow-right" size={15} />
            </button>
          {:else if phase === "running"}
            <button class="btn btn-quiet h-10 px-5 text-[14px]" onclick={() => api.cancelInstall()}>Cancel</button>
            <span class="text-[12.5px] text-ink-3">You can leave this running; downloads resume if interrupted.</span>
          {:else}
            <button class="btn btn-primary h-10 px-5 text-[14px]" disabled={!check || tight} onclick={install}>
              <Icon name="download" size={15} /> {phase === "failed" ? "Retry install" : "Install"}
            </button>
            <span class="text-[12.5px] text-ink-3">Resumable, and every file is checksum-verified.</span>
          {/if}
        </div>
        {#if error}
          <p class="mt-4 rounded-lg border border-danger/40 bg-danger/5 px-3 py-2.5 text-[12.5px] text-danger">{error}</p>
        {/if}
      </section>

      <!-- Right: the pipeline -->
      <section class="pt-2">
        <div class="mb-4 flex items-baseline justify-between">
          <h2 class="text-[14px] font-semibold">Installation</h2>
          {#if phase === "running" && started}
            <span class="num text-[12px] text-ink-3">{fmtDuration(now - started)} elapsed</span>
          {/if}
        </div>
        <ol class="relative">
          {#each STEPS as s, i}
            {@const ev = steps[s.key]}
            {@const st = stepState(s.key)}
            <li class="relative flex gap-3.5 pb-6 last:pb-0">
              {#if i < STEPS.length - 1}
                <span
                  class="absolute top-6 bottom-0 left-[9px] w-px {st === 'done' || st === 'skipped' ? 'bg-accent/60' : 'bg-line-strong'}"
                  aria-hidden="true"
                ></span>
              {/if}
              <span class="relative z-10 mt-0.5 flex size-[19px] items-center justify-center rounded-full bg-page">
                <StatusIcon
                  size={19}
                  status={st === "pending" || st === "idle" ? "queued" : st === "active" ? "running" : st}
                  progress={st === "active" && ev && ev.total > 1 ? ev.done / ev.total : null}
                />
              </span>
              <div class="min-w-0 flex-1">
                <div class="flex items-baseline justify-between gap-3">
                  <span class="font-medium {st === 'pending' || st === 'idle' ? 'text-ink-2' : 'text-ink'}">{s.title}</span>
                  {#if st === "active" && ev && ev.total > 1}
                    <span class="num shrink-0 text-[12px] text-ink-3">{Math.floor((ev.done / ev.total) * 100)}%</span>
                  {/if}
                </div>
                <p class="mt-0.5 text-[12.5px] {st === 'error' ? 'text-danger' : 'text-ink-3'}">
                  {ev?.message || (s.key === "engine" ? `llama.cpp b12900 for ${flavorLabel}` : s.key === "cleanup" && keepWeights ? "Original weights will be kept" : s.detail)}
                </p>
                {#if st === "active" && ev && ev.total > 1}
                  <div class="mt-2 h-1 overflow-hidden rounded-full bg-sunken">
                    <div class="h-full rounded-full bg-accent transition-[width] duration-300" style="width:{(ev.done / ev.total) * 100}%"></div>
                  </div>
                  {#if ev.rate > 0}
                    <div class="num mt-1.5 text-[11.5px] text-ink-3">
                      {mb(ev.done)} of {mb(ev.total)}, {(ev.rate / 1e6).toFixed(0)} MB/s, about {fmtDuration(((ev.total - ev.done) / ev.rate) * 1000)} left
                    </div>
                  {/if}
                {/if}
              </div>
            </li>
          {/each}
        </ol>

        <div class="mt-8 rounded-[10px] border border-line px-4 py-3.5 text-[12px] leading-relaxed text-ink-3">
          CellGemma is released by Google DeepMind under Apache 2.0 (revision {check?.model_revision.slice(0, 7) ?? "…"}).
          Predictions are research hypotheses that need laboratory validation and must not be used for clinical decisions.
          CellGemma Workbench is an independent app and is not affiliated with Google.
        </div>
      </section>
    </div>
  </div>
</div>
