<script lang="ts">
  import { save } from "@tauri-apps/plugin-dialog";
  import { goto } from "$app/navigation";
  import { api, on, errText, type RunDetail, type RunProgress, type PromptPreview } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { composer } from "$lib/composer.svelte";
  import { fmtDuration, fmtInt, fmtWhen, parseStream, KIND_LABEL } from "$lib/format";
  import Butterfly, { type BRow } from "./Butterfly.svelte";
  import GeneTable from "./GeneTable.svelte";
  import Icon from "./Icon.svelte";
  import StatusIcon from "./StatusIcon.svelte";

  let { runId, compact = false }: { runId: number; compact?: boolean } = $props();

  let detail = $state<RunDetail | null>(null);
  let liveText = $state("");
  let metric = $state<"lfc" | "residual">("lfc");
  let rows = $state(25);
  let tab = $state<"genes" | "prompt" | "output" | "notes">("genes");
  let prompt = $state<PromptPreview | null>(null);
  let notes = $state("");
  let tags = $state("");
  let menu = $state(false);

  async function load(id: number) {
    try {
      detail = await api.getRun(id);
      notes = detail.notes;
      tags = detail.summary.tags.join(", ");
      if (detail.summary.status === "running") await catchUp(id);
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  /** Fetch everything generated so far (the view may open mid-run). */
  async function catchUp(id: number) {
    const text = await api.runPartial(id);
    if (id === runId && text.length > liveText.length) liveText = text;
  }

  /** Merge a streamed delta using its offset, so nothing is duplicated or skipped. */
  function merge(p: RunProgress) {
    if (!p.delta) return;
    const end = liveText.length;
    if (p.offset === end) liveText += p.delta;
    else if (p.offset < end) {
      const fresh = p.delta.slice(end - p.offset);
      if (fresh) liveText += fresh;
    } else catchUp(p.id);
  }

  $effect(() => {
    const id = runId;
    liveText = "";
    prompt = null;
    tab = "genes";
    load(id);
    const a = on<RunProgress>("run-progress", (p) => {
      if (p.id !== id) return;
      merge(p);
      if (detail && detail.summary.status === "queued") detail.summary.status = "running";
    });
    const b = on<{ id: number }>("run-finished", (p) => p.id === id && load(id));
    const c = on<{ id: number }>("run-started", (p) => p.id === id && load(id));
    return () => {
      a();
      b();
      c();
    };
  });

  const s = $derived(detail?.summary);
  const live = $derived(!!s && (s.status === "running" || s.status === "queued"));
  const prog = $derived(app.progress[runId]);

  const lists = $derived.by(() => {
    if (!detail) return { up: [] as BRow[], down: [] as BRow[] };
    if (live || detail.calls.length === 0) {
      const p = parseStream(liveText);
      return {
        up: p.up.map((g, i) => ({ gene: g, rank: i, value: null })),
        down: p.down.map((g, i) => ({ gene: g, rank: i, value: null })),
      };
    }
    const toRow = (c: RunDetail["calls"][number]): BRow => ({
      gene: c.gene,
      rank: c.rank,
      value: metric === "lfc" ? c.lfc : c.residual,
      lfc: c.lfc,
      residual: c.residual,
      pred: c.pred_expr,
      support: c.support,
    });
    return {
      up: detail.calls.filter((c) => c.direction > 0).sort((a, b) => a.rank - b.rank).map(toRow),
      down: detail.calls.filter((c) => c.direction < 0).sort((a, b) => a.rank - b.rank).map(toRow),
    };
  });

  const tokRate = $derived(prog && prog.elapsed_ms > 0 ? (prog.tokens / prog.elapsed_ms) * 1000 : 0);
  const eta = $derived(prog && tokRate > 0 ? ((prog.max_tokens - prog.tokens) / tokRate) * 1000 : null);

  async function loadPrompt() {
    if (!detail || prompt) return;
    try {
      prompt = await api.previewPrompt(detail.summary.dataset, detail.summary.control_id, detail.spec);
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  async function toggleStar() {
    if (!detail) return;
    detail.summary.starred = !detail.summary.starred;
    await api.updateRun(runId, { starred: detail.summary.starred });
  }

  async function saveMeta() {
    await api.updateRun(runId, { notes, tags: tags.split(",").map((t) => t.trim()).filter(Boolean) });
    app.toast("Notes saved", "ok");
  }

  async function exportAs(format: "csv" | "json") {
    menu = false;
    if (!detail) return;
    const base = detail.summary.label.replace(/[^\w.+-]+/g, "_").slice(0, 60);
    const path = await save({
      defaultPath: `${base}_run${runId}.${format}`,
      filters: [{ name: format.toUpperCase(), extensions: [format] }],
    });
    if (!path) return;
    try {
      await api.exportRun(runId, path, format);
      app.toast(`Exported to ${path}`, "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  function openInPredict() {
    if (!detail) return;
    composer.load(detail.summary.dataset, detail.summary.control_id, $state.snapshot(detail.spec), $state.snapshot(detail.params));
    composer.currentRun = runId;
    goto("/");
  }

  async function act(fn: () => Promise<void>, msg?: string) {
    try {
      await fn();
      if (msg) app.toast(msg, "ok");
      await load(runId);
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  const STATUS: Record<string, string> = { queued: "Queued", running: "Running", done: "Done", failed: "Failed", cancelled: "Cancelled" };
  function properties(): [string, string][] {
    if (!detail || !s) return [];
    return [
      ["Status", STATUS[s.status] ?? s.status],
      ["Dataset", app.datasetTitle(s.dataset)],
      ["Control cell", s.control_label],
      ["Type", KIND_LABEL[s.kind]],
      ["Induced", fmtInt(s.n_up)],
      ["Repressed", fmtInt(s.n_down)],
      ["Replicates", String(s.replicates)],
      ["Seed", String(detail.params.seed ?? "–")],
      ["Tokens", fmtInt(s.n_tokens)],
      ["Time", fmtDuration(s.duration_ms)],
      ["Created", fmtWhen(s.created_at)],
      ["Engine", detail.engine ?? "–"],
    ];
  }

  async function remove() {
    await api.deleteRuns([runId]);
    if (composer.currentRun === runId) composer.currentRun = null;
    app.toast("Run deleted", "ok");
    goto(compact ? "/" : "/history");
  }
</script>

{#if detail && s}
  <div class={compact ? "" : "grid min-h-full grid-cols-[minmax(0,1fr)_272px]"}>
    <article class="flex min-w-0 flex-col gap-6 {compact ? '' : 'px-10 pt-7 pb-14'}">
      <header class="flex items-start gap-4">
        <div class="min-w-0 flex-1">
          <div class="mb-2 flex flex-wrap items-center gap-2 text-[12.5px] text-ink-2">
            <StatusIcon status={s.status} progress={prog ? prog.tokens / prog.max_tokens : null} />
            <span class="chip">{KIND_LABEL[s.kind]}</span>
            <span>{app.datasetTitle(s.dataset)}</span>
            <span class="text-ink-3">in</span>
            <span>{s.control_label}</span>
            {#if s.screen_id}
              <a class="text-ink-3 underline-offset-2 hover:text-ink hover:underline" href="/screens/{s.screen_id}">from a screen</a>
            {/if}
          </div>
          <h1 class="title-serif text-[30px] break-words">{s.label}</h1>
        </div>
        {#if compact}
          <div class="flex shrink-0 items-center gap-1 pt-0.5">
            <button class="btn btn-ghost btn-sm btn-icon" aria-label={s.starred ? "Unstar" : "Star"} aria-pressed={s.starred} onclick={toggleStar}>
              <Icon name={s.starred ? "star-fill" : "star"} size={15} class={s.starred ? "text-down" : ""} />
            </button>
            {#if live}
              <button class="btn btn-quiet btn-sm" onclick={() => act(() => api.cancelRun(runId), "Run cancelled")}><Icon name="stop" size={10} /> Cancel</button>
            {:else}
              {#if s.status === "failed" || s.status === "cancelled"}
                <button class="btn btn-quiet btn-sm" onclick={() => act(() => api.retryRun(runId), "Queued again")}><Icon name="retry" size={13} /> Retry</button>
              {/if}
              <a class="btn btn-quiet btn-sm" href="/runs/{runId}">Open</a>
              {@render exportMenu()}
            {/if}
          </div>
        {/if}
      </header>

      {#if s.status === "failed"}
        <div class="rounded-lg border border-danger/40 bg-danger/5 px-4 py-3 text-[12.5px] text-danger">{s.error}</div>
      {/if}

      {#if live}
        <section aria-live="polite" class="rounded-[10px] border border-line bg-raised px-4 py-3.5">
          <div class="flex items-baseline justify-between text-[12.5px]">
            <span class="text-ink-2">
              {#if s.status === "queued"}
                Waiting for a free engine slot
              {:else if prog}
                Generating ranked genes, <span class="num text-ink">{fmtInt(prog.tokens)}</span> of <span class="num">{fmtInt(prog.max_tokens)}</span> tokens
              {:else}
                Preparing the prompt
              {/if}
            </span>
            {#if prog && eta != null}
              <span class="num text-ink-3">{tokRate.toFixed(0)} tok/s, about {fmtDuration(eta)} left</span>
            {/if}
          </div>
          <div class="mt-2.5 h-1 overflow-hidden rounded-full bg-sunken">
            <div class="h-full rounded-full bg-accent transition-[width] duration-300" style="width:{prog ? (prog.tokens / prog.max_tokens) * 100 : 0}%"></div>
          </div>
        </section>
      {:else if s.status === "done" && compact}
        <dl class="grid grid-cols-5 overflow-hidden rounded-[10px] border border-line">
          {#each [["Induced genes", fmtInt(s.n_up)], ["Repressed genes", fmtInt(s.n_down)], ["Tokens", fmtInt(s.n_tokens)], ["Time", fmtDuration(s.duration_ms)], ["Replicates", String(s.replicates)]] as [k, v], i}
            <div class="px-4 py-3 {i ? 'border-l border-line' : ''}">
              <dt class="text-[11.5px] text-ink-3">{k}</dt>
              <dd class="mt-0.5 text-[18px] font-semibold tracking-[-0.01em]">{v}</dd>
            </div>
          {/each}
        </dl>
      {/if}

      {#if lists.up.length || lists.down.length}
        <section>
          <div class="mb-3 flex items-center justify-between">
            <h2 class="text-[13px] font-semibold">
              {live ? "Genes as they are generated" : `Top ${rows} genes per direction`}
            </h2>
            {#if !live}
              <div class="flex items-center gap-2">
                <div class="seg" role="group" aria-label="Value shown">
                  <button aria-pressed={metric === "lfc"} onclick={() => (metric = "lfc")}>Log fold change</button>
                  <button aria-pressed={metric === "residual"} onclick={() => (metric = "residual")}>Residual</button>
                </div>
                <div class="seg" role="group" aria-label="Rows">
                  {#each [25, 50, 100] as n}
                    <button aria-pressed={rows === n} onclick={() => (rows = n)}>{n}</button>
                  {/each}
                </div>
              </div>
            {/if}
          </div>
          <div class="rounded-[10px] border border-line px-4 pt-3 pb-2">
            <Butterfly up={lists.up} down={lists.down} {live} rows={live ? 40 : rows} metric={metric === "lfc" ? "LFC" : "residual"} replicates={s.replicates} />
          </div>
          {#if !live}
            <p class="mt-2.5 max-w-[80ch] text-[12px] text-ink-3">
              Rank is CellGemma's ordering relative to the dataset-wide mean shift. Bars show
              {metric === "lfc" ? "log fold change of predicted versus control expression" : "the decoder's residual over the mean shift"}.
            </p>
          {/if}
        </section>
      {:else if s.status === "done"}
        <p class="text-[13px] text-ink-2">The model output contained no genes from this dataset's gene list.</p>
      {/if}

      {#if !live}
        <section>
          <div class="mb-4 flex gap-1 border-b border-line text-[12.5px]" role="tablist">
            {#each [["genes", "All genes"], ["prompt", "Prompt"], ["output", "Model output"], ["notes", "Notes and tags"]] as [k, label]}
              <button
                role="tab"
                aria-selected={tab === k}
                class="-mb-px border-b-2 px-2 pb-2 font-medium {tab === k ? 'border-accent text-ink' : 'border-transparent text-ink-3 hover:text-ink'}"
                onclick={() => {
                  tab = k as typeof tab;
                  if (k === "prompt") loadPrompt();
                }}>{label}</button
              >
            {/each}
          </div>

          {#if tab === "genes"}
            {#if detail.calls.length}
              <GeneTable calls={detail.calls} replicates={s.replicates} />
            {:else}
              <p class="text-[13px] text-ink-3">No gene calls yet.</p>
            {/if}
          {:else if tab === "prompt"}
            <div class="space-y-4">
              <div>
                <div class="label">Perturbation text</div>
                <pre class="max-h-60 overflow-auto rounded-lg border border-line bg-raised p-3 font-mono text-[11.5px] whitespace-pre-wrap">{detail.pert_text}</pre>
              </div>
              {#if prompt}
                <div>
                  <div class="label">Full prompt, {prompt.source_genes} control genes and {prompt.mean_genes} mean-shift genes</div>
                  <pre class="max-h-96 overflow-auto rounded-lg border border-line bg-raised p-3 font-mono text-[11px] whitespace-pre-wrap break-all">{prompt.prompt}</pre>
                </div>
              {/if}
              <p class="text-[12px] text-ink-3">
                Sampling: temperature {detail.params.temperature}, top-k {detail.params.top_k}, top-p {detail.params.top_p},
                up to {fmtInt(detail.params.max_tokens)} tokens. {detail.engine ?? ""}
              </p>
            </div>
          {:else if tab === "output"}
            {#each detail.raw_output as text, i}
              <div class="mb-4">
                {#if detail.raw_output.length > 1}<div class="label">Replicate {i + 1}</div>{/if}
                <pre class="max-h-80 overflow-auto rounded-lg border border-line bg-raised p-3 font-mono text-[11px] whitespace-pre-wrap">{text}</pre>
              </div>
            {:else}
              <p class="text-[13px] text-ink-3">No output recorded.</p>
            {/each}
          {:else if tab === "notes"}
            <div class="max-w-[640px] space-y-4">
              <div>
                <label class="label" for="notes">Notes</label>
                <textarea id="notes" class="field" rows="5" bind:value={notes} placeholder="Observations, follow-up experiments, caveats"></textarea>
              </div>
              <div>
                <label class="label" for="tags">Tags, separated by commas</label>
                <input id="tags" class="field" bind:value={tags} placeholder="e.g. HDAC inhibitors, thyroid" />
              </div>
              <button class="btn btn-primary btn-sm" onclick={saveMeta}>Save notes</button>
            </div>
          {/if}
        </section>
      {/if}
    </article>

    {#if !compact}
      <aside class="border-l border-line px-5 pt-7 pb-10 text-[12.5px]">
        <div class="mb-3 flex flex-wrap items-center gap-1.5">
          <button class="btn btn-quiet btn-sm btn-icon" aria-label={s.starred ? "Unstar" : "Star"} aria-pressed={s.starred} onclick={toggleStar}>
            <Icon name={s.starred ? "star-fill" : "star"} size={14} class={s.starred ? "text-down" : ""} />
          </button>
          {#if live}
            <button class="btn btn-quiet btn-sm" onclick={() => act(() => api.cancelRun(runId), "Run cancelled")}><Icon name="stop" size={10} /> Cancel</button>
          {:else}
            {#if s.status === "failed" || s.status === "cancelled"}
              <button class="btn btn-quiet btn-sm" onclick={() => act(() => api.retryRun(runId), "Queued again")}><Icon name="retry" size={13} /> Retry</button>
            {/if}
            <button class="btn btn-quiet btn-sm" onclick={openInPredict}>Edit and rerun</button>
            {@render exportMenu()}
          {/if}
        </div>
        <dl class="divide-y divide-line">
          {#each properties() as [k, v]}
            <div class="flex items-start gap-3 py-2">
              <dt class="w-24 shrink-0 text-ink-3">{k}</dt>
              <dd class="min-w-0 flex-1 break-words text-ink">{v}</dd>
            </div>
          {/each}
          {#if s.tags.length}
            <div class="flex items-start gap-3 py-2">
              <dt class="w-24 shrink-0 text-ink-3">Tags</dt>
              <dd class="flex flex-wrap gap-1">{#each s.tags as t}<span class="chip">{t}</span>{/each}</dd>
            </div>
          {/if}
        </dl>
        <button class="btn btn-ghost btn-sm mt-4 text-danger" onclick={remove}><Icon name="trash" size={13} /> Delete run</button>
      </aside>
    {/if}
  </div>
{/if}

{#snippet exportMenu()}
  <div class="relative">
    <button class="btn btn-quiet btn-sm" disabled={s?.status !== "done"} onclick={() => (menu = !menu)} aria-expanded={menu}>
      <Icon name="download" size={13} /> Export
    </button>
    {#if menu}
      <div class="absolute right-0 z-30 mt-1 w-52 rounded-lg border border-line-strong bg-raised p-1 shadow-[var(--shadow-pop)]">
        <button class="w-full rounded-md px-2.5 py-1.5 text-left text-[12.5px] hover:bg-hover" onclick={() => exportAs("csv")}>Gene calls as CSV</button>
        <button class="w-full rounded-md px-2.5 py-1.5 text-left text-[12.5px] hover:bg-hover" onclick={() => exportAs("json")}>Full record as JSON</button>
      </div>
    {/if}
  </div>
{/snippet}
