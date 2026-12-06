<script lang="ts">
  import { api, errText, type ControlInfo, type PromptPreview } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { composer } from "$lib/composer.svelte";
  import { CATEGORY_LABEL, fmtInt } from "$lib/format";
  import { blank, isComplete, naturalKind } from "$lib/pert";
  import PerturbationEditor from "$lib/components/PerturbationEditor.svelte";
  import RunView from "$lib/components/RunView.svelte";
  import ImportControl from "$lib/components/ImportControl.svelte";
  import Icon from "$lib/components/Icon.svelte";

  let controls = $state<ControlInfo[]>([]);
  let advanced = $state(false);
  let submitting = $state(false);
  let preview = $state<PromptPreview | null>(null);
  let previewOpen = $state(false);
  let importing = $state(false);

  const ds = $derived(app.datasets.find((d) => d.name === composer.dataset));
  const groups = $derived(
    Object.entries(CATEGORY_LABEL)
      .map(([cat, label]) => ({ label, items: app.datasets.filter((d) => d.category === cat) }))
      .filter((g) => g.items.length),
  );

  async function loadControls(name: string) {
    controls = await api.listControls(name);
    if (!controls.some((c) => c.id === composer.controlId)) composer.controlId = controls[0]?.id ?? null;
  }

  $effect(() => {
    loadControls(composer.dataset);
  });

  // After a restart, reopen the most recent single prediction.
  $effect(() => {
    if (composer.currentRun != null) return;
    api.listRuns({ limit: 1 }).then((p) => {
      if (p.runs[0] && composer.currentRun == null) composer.currentRun = p.runs[0].id;
    });
  });

  let lastDataset = composer.dataset;
  function onDatasetChange() {
    if (composer.dataset === lastDataset) return;
    lastDataset = composer.dataset;
    const kind = naturalKind(ds?.category);
    if (composer.spec.kind !== kind && composer.spec.kind !== "combo" && composer.spec.kind !== "custom") {
      composer.spec = blank(kind);
    }
  }

  const ready = $derived(!!composer.controlId && isComplete(composer.spec));

  async function run() {
    if (!ready || submitting || !composer.controlId || !app.settings) return;
    submitting = true;
    try {
      const id = await api.createRun({
        dataset: composer.dataset,
        control_id: composer.controlId,
        spec: $state.snapshot(composer.spec),
        params: composer.params(app.settings.defaults),
      });
      composer.currentRun = id;
      app.refreshQueue();
      app.refreshRecent();
    } catch (e) {
      app.toast(errText(e), "error");
    } finally {
      submitting = false;
    }
  }

  async function showPreview() {
    if (!composer.controlId) return;
    try {
      preview = await api.previewPrompt(composer.dataset, composer.controlId, $state.snapshot(composer.spec));
      previewOpen = true;
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  function onkeydown(e: KeyboardEvent) {
    if ((e.ctrlKey || e.metaKey) && e.key === "Enter") {
      run();
      e.preventDefault();
    }
  }

  const etaMinutes = $derived(Math.max(1, Math.round((composer.maxTokens * composer.replicates) / 35 / 60)));
</script>

<svelte:window {onkeydown} />

<div class="flex min-h-0 flex-1">
  <!-- Composer -->
  <aside class="flex w-[400px] shrink-0 flex-col border-r border-line">
    <div class="flex-1 overflow-y-auto px-6 pt-6 pb-4">
      <h1 class="title-serif text-[32px]">Predict</h1>
      <p class="mt-1 text-[13px] text-ink-2">Simulate one perturbation on one control cell.</p>

      <ol class="mt-6 space-y-7">
        <li>
          <h2 class="mb-3 flex items-center gap-2 text-[13.5px] font-semibold">
            <span class="num inline-flex size-5 items-center justify-center rounded-full bg-sunken text-[11px] text-ink-2">1</span>
            Cell context
          </h2>
          <div class="space-y-3">
            <div>
              <label class="label" for="dataset">Dataset and decoder</label>
              <select id="dataset" class="field" bind:value={composer.dataset} onchange={onDatasetChange}>
                {#each groups as g}
                  <optgroup label={g.label}>
                    {#each g.items as d}
                      <option value={d.name}>{d.title}</option>
                    {/each}
                  </optgroup>
                {/each}
              </select>
              {#if ds}
                <p class="mt-1.5 text-[12px] text-ink-3">{ds.description}. {fmtInt(ds.gene_count)} genes.</p>
              {/if}
            </div>
            <div>
              <div class="flex items-baseline justify-between">
                <label class="label" for="control">Control cell</label>
                <button class="text-[12px] text-ink-3 hover:text-ink" onclick={() => (importing = true)}>Import profile</button>
              </div>
              {#if controls.length}
                <select id="control" class="field" bind:value={composer.controlId}>
                  {#each controls as c}
                    <option value={c.id}>{c.label}{c.source === "imported" ? " (imported)" : ""}</option>
                  {/each}
                </select>
                {@const cur = controls.find((c) => c.id === composer.controlId)}
                {#if cur}
                  <p class="mt-1.5 text-[12px] text-ink-3">{fmtInt(cur.n_expressed)} expressed genes; the top 1,000 form the prompt.</p>
                {/if}
              {:else}
                <div class="rounded-lg border border-dashed border-line-strong px-3 py-3 text-[12.5px] text-ink-2">
                  This dataset has no sample cells. Import a baseline expression profile to use it.
                  <button class="btn btn-quiet btn-sm mt-2" onclick={() => (importing = true)}>
                    <Icon name="upload" size={13} /> Import profile
                  </button>
                </div>
              {/if}
            </div>
          </div>
        </li>

        <li>
          <h2 class="mb-3 flex items-center gap-2 text-[13.5px] font-semibold">
            <span class="num inline-flex size-5 items-center justify-center rounded-full bg-sunken text-[11px] text-ink-2">2</span>
            Perturbation
          </h2>
          <PerturbationEditor bind:spec={composer.spec} />
        </li>

        <li>
          <h2 class="mb-3 flex items-center gap-2 text-[13.5px] font-semibold">
            <span class="num inline-flex size-5 items-center justify-center rounded-full bg-sunken text-[11px] text-ink-2">3</span>
            Sampling
          </h2>
          <div class="flex items-center justify-between">
            <span class="label !mb-0" id="reps-label">Replicates</span>
            <div class="seg" role="group" aria-labelledby="reps-label">
              {#each [1, 2, 4, 8] as n}
                <button aria-pressed={composer.replicates === n} onclick={() => (composer.replicates = n)}>{n}</button>
              {/each}
            </div>
          </div>
          <p class="mt-1.5 text-[12px] text-ink-3">Independent samples at temperature 0.7, averaged into one result.</p>
          <button class="mt-3 flex items-center gap-1 text-[12px] text-ink-3 hover:text-ink" onclick={() => (advanced = !advanced)} aria-expanded={advanced}>
            <Icon name={advanced ? "chevron-down" : "chevron-right"} size={13} /> Advanced
          </button>
          {#if advanced}
            <div class="mt-3 grid grid-cols-2 gap-3">
              <div>
                <label class="label" for="seed">Seed</label>
                <input id="seed" class="field num" placeholder="Random" inputmode="numeric" bind:value={composer.seed} />
              </div>
              <div>
                <label class="label" for="maxtok">Max tokens</label>
                <select id="maxtok" class="field num" bind:value={composer.maxTokens}>
                  <option value={8192}>8,192 (model card)</option>
                  <option value={4096}>4,096</option>
                  <option value={2048}>2,048 (quick look)</option>
                </select>
              </div>
            </div>
            {#if composer.maxTokens < 8192}
              <p class="mt-2 text-[12px] text-ink-3">Shorter outputs list fewer genes than the evaluated setup, which also shifts the decoder's inputs.</p>
            {/if}
          {/if}
        </li>
      </ol>
    </div>
    <div class="border-t border-line px-6 py-4">
      <div class="flex gap-2">
        <button class="btn btn-primary flex-1" disabled={!ready || submitting} onclick={run} title="Ctrl Enter">
          <Icon name="play" size={13} /> Run prediction
          <span class="ml-1 rounded border border-current/25 px-1 text-[10.5px] font-medium opacity-70">Ctrl ↵</span>
        </button>
        <button class="btn btn-quiet" disabled={!ready} onclick={showPreview}>Prompt</button>
      </div>
      <p class="mt-2 text-[12px] text-ink-3">
        {#if app.engine.state !== "ready"}
          The engine is not running; the run will wait in the queue until it starts.
        {:else}
          About {etaMinutes} min on this GPU when a slot is free.
        {/if}
      </p>
    </div>
  </aside>

  <!-- Result -->
  <section class="min-w-0 flex-1 overflow-y-auto">
    <div class="mx-auto max-w-[1060px] px-10 pt-7 pb-14">
      {#if composer.currentRun}
        <RunView runId={composer.currentRun} compact />
      {:else}
        <div class="flex min-h-[60vh] flex-col items-start justify-center">
          <svg width="240" height="110" viewBox="0 0 240 110" aria-hidden="true" class="mb-8">
            {#each Array(8) as _, i}
              <rect x={120 - 7 - (84 - i * 9)} y={i * 13} width={84 - i * 9} height="5" rx="2.5" fill="var(--c-down)" opacity={0.9 - i * 0.09} />
              <rect x={127} y={i * 13} width={90 - i * 10} height="5" rx="2.5" fill="var(--c-up)" opacity={0.9 - i * 0.09} />
            {/each}
          </svg>
          <h2 class="title-serif text-[28px]">Nothing run yet</h2>
          <p class="mt-2 max-w-[54ch] text-[13.5px] text-ink-2">
            Pick a control cell and describe a perturbation. CellGemma ranks the genes that move beyond the
            dataset's average response, and the decoder turns that ranking into predicted fold changes.
          </p>
          <p class="mt-3 text-[12.5px] text-ink-3">
            The form starts with the model card's example. Press <span class="kbd">Ctrl ↵</span> to run it.
          </p>
        </div>
      {/if}
    </div>
  </section>
</div>

{#if previewOpen && preview}
  <div class="fixed inset-0 z-40 flex justify-end bg-black/30" role="presentation" onclick={() => (previewOpen = false)}>
    <div
      class="flex h-full w-[640px] flex-col border-l border-line bg-surface shadow-[var(--shadow-pop)]"
      role="dialog"
      aria-modal="true"
      aria-label="Prompt preview"
      tabindex="-1"
      onclick={(e) => e.stopPropagation()}
      onkeydown={(e) => e.key === "Escape" && (previewOpen = false)}
    >
      <div class="flex h-11 items-center justify-between border-b border-line px-5">
        <div class="flex items-baseline gap-3">
          <h2 class="font-semibold">Prompt preview</h2>
          <span class="text-[12px] text-ink-3">
            {preview.source_genes} control genes, {preview.mean_genes} mean-shift genes, about {fmtInt(preview.approx_tokens)} tokens
          </span>
        </div>
        <button class="btn btn-ghost btn-sm btn-icon" aria-label="Close" onclick={() => (previewOpen = false)}><Icon name="x" size={15} /></button>
      </div>
      <div class="flex-1 overflow-y-auto px-5 py-4">
        <div class="label">Perturbation text</div>
        <pre class="mb-5 rounded-lg border border-line bg-raised p-3 font-mono text-[11.5px] whitespace-pre-wrap">{preview.pert_text}</pre>
        <div class="label">Full user turn</div>
        <pre class="rounded-lg border border-line bg-raised p-3 font-mono text-[11px] whitespace-pre-wrap break-all">{preview.prompt}</pre>
      </div>
    </div>
  </div>
{/if}

{#if importing}
  <ImportControl
    dataset={composer.dataset}
    onclose={async (id) => {
      importing = false;
      if (id) {
        await loadControls(composer.dataset);
        composer.controlId = id;
        app.refreshDatasets();
      }
    }}
  />
{/if}
