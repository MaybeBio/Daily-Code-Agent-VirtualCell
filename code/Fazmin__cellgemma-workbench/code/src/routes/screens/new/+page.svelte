<script lang="ts">
  import { open } from "@tauri-apps/plugin-dialog";
  import { readTextFile } from "$lib/files";
  import { goto } from "$app/navigation";
  import { api, errText, type ControlInfo, type PertSpec } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { CATEGORY_LABEL, fmtDuration, fmtInt } from "$lib/format";
  import { naturalKind } from "$lib/pert";
  import GeneSearch from "$lib/components/GeneSearch.svelte";
  import Icon from "$lib/components/Icon.svelte";
  import PageHeader from "$lib/components/PageHeader.svelte";

  type Kind = "drug" | "knockdown" | "cytokine" | "clinical";

  let name = $state("");
  let dataset = $state("tahoe");
  let controlId = $state<number | null>(null);
  let controls = $state<ControlInfo[]>([]);
  let kind = $state<Kind>("drug");
  let text = $state("");
  let concentration = $state("1");
  let unit = $state("uM");
  let target = $state("");
  let replicates = $state(1);
  let fixedSeed = $state("");
  let items = $state<PertSpec[]>([]);
  let errors = $state<string[]>([]);
  let busy = $state(false);

  const ds = $derived(app.datasets.find((d) => d.name === dataset));
  const groups = $derived(
    Object.entries(CATEGORY_LABEL)
      .map(([cat, label]) => ({ label, items: app.datasets.filter((d) => d.category === cat) }))
      .filter((g) => g.items.length),
  );

  $effect(() => {
    const d = dataset;
    api.listControls(d).then((c) => {
      controls = c;
      if (!c.some((x) => x.id === controlId)) controlId = c[0]?.id ?? null;
    });
  });

  let timer: ReturnType<typeof setTimeout>;
  $effect(() => {
    const [k, t, c, u] = [kind, text, concentration, unit];
    clearTimeout(timer);
    timer = setTimeout(async () => {
      if (!t.trim()) {
        items = [];
        errors = [];
        return;
      }
      try {
        const r = await api.parseScreenInput(k, t, c, u);
        items = r.items;
        errors = r.errors;
      } catch (e) {
        errors = [errText(e)];
      }
    }, 250);
  });

  async function loadFile() {
    const f = await open({ title: "Perturbation list", filters: [{ name: "CSV, TSV or text", extensions: ["csv", "tsv", "txt"] }] });
    if (typeof f === "string") text = await readTextFile(f);
  }

  const placeholder = $derived(
    kind === "drug"
      ? "name, SMILES, concentration, unit\nPanobinostat, Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1, 0.5, uM\nTrametinib, CC1=C2C(=C(N(C1=O)C)NC3=C(C=C(C=C3)I)F)C(=O)N(C(=O)N2C4=CC=CC(=C4)NC(=O)C)C5CC5"
      : kind === "clinical"
        ? "One treatment per line"
        : "Gene symbols separated by spaces, commas or new lines, e.g.\nMYC MAX BRD4 EP300",
  );

  // ~35 tok/s per stream, throughput scales with parallel slots (conservatively ×0.75 each).
  const slots = $derived(app.settings?.parallel_slots ?? 4);
  const estimate = $derived(
    items.length ? ((items.length * replicates * 8192) / (35 * Math.max(1, slots * 0.75))) * 1000 : 0,
  );

  async function create() {
    if (!controlId || !app.settings) return;
    busy = true;
    try {
      const seed = fixedSeed.trim() ? Number.parseInt(fixedSeed, 10) : null;
      const id = await api.createScreen({
        name,
        dataset,
        control_id: controlId,
        target_gene: target || null,
        params: { ...app.settings.defaults, replicates, seed: Number.isFinite(seed) ? seed : null },
        items: $state.snapshot(items),
      });
      app.refreshQueue();
      goto(`/screens/${id}`);
    } catch (e) {
      app.toast(errText(e), "error");
    } finally {
      busy = false;
    }
  }
</script>

<PageHeader crumbs={[{ label: "Screens", href: "/screens" }, { label: "New screen" }]}>
  {#snippet actions()}
    <button class="btn btn-primary btn-sm" disabled={!items.length || !controlId || busy} onclick={create}>
      <Icon name="play" size={11} /> Start screen
    </button>
  {/snippet}
</PageHeader>

<div class="min-h-0 flex-1 overflow-y-auto">
  <div class="mx-auto max-w-[860px] px-10 pt-7 pb-16">
    <h1 class="title-serif text-[34px]">New screen</h1>
    <p class="mt-1.5 max-w-[62ch] text-[13px] text-ink-2">
      Run many perturbations against the same control cell. Each one is queued as its own prediction and
      the queue survives restarts.
    </p>

    <div class="mt-8 grid grid-cols-2 gap-x-6 gap-y-5">
      <div class="col-span-2">
        <label class="label" for="sname">Name</label>
        <input id="sname" class="field" bind:value={name} placeholder="e.g. HDAC inhibitors in A549" />
      </div>
      <div>
        <label class="label" for="sds">Dataset and decoder</label>
        <select
          id="sds"
          class="field"
          bind:value={dataset}
          onchange={() => {
            const k = naturalKind(ds?.category);
            kind = (k === "combo" || k === "custom" ? "drug" : k) as Kind;
          }}
        >
          {#each groups as g}
            <optgroup label={g.label}>
              {#each g.items as d}<option value={d.name}>{d.title}</option>{/each}
            </optgroup>
          {/each}
        </select>
      </div>
      <div>
        <label class="label" for="sctl">Control cell</label>
        <select id="sctl" class="field" bind:value={controlId} disabled={!controls.length}>
          {#each controls as c}<option value={c.id}>{c.label}</option>{:else}<option>Import a profile on the Predict page</option>{/each}
        </select>
      </div>
    </div>

    <section class="mt-8">
      <div class="mb-3 flex items-center justify-between">
        <div class="seg" role="group" aria-label="Perturbation type">
          {#each [["drug", "Drugs"], ["knockdown", "Knockdowns"], ["cytokine", "Cytokines"], ["clinical", "Clinical"]] as [k, l]}
            <button aria-pressed={kind === k} onclick={() => (kind = k as Kind)}>{l}</button>
          {/each}
        </div>
        <button class="btn btn-quiet btn-sm" onclick={loadFile}><Icon name="upload" size={14} /> Load file</button>
      </div>
      <textarea class="field font-mono text-[12px]" rows="9" spellcheck="false" {placeholder} bind:value={text}></textarea>
      {#if kind === "drug"}
        <div class="mt-3 flex items-end gap-3">
          <div class="w-40">
            <label class="label" for="dconc">Default concentration</label>
            <input id="dconc" class="field num" bind:value={concentration} />
          </div>
          <div class="w-28">
            <label class="label" for="dunit">Unit</label>
            <select id="dunit" class="field" bind:value={unit}><option>nM</option><option>uM</option><option>mM</option></select>
          </div>
          <p class="pb-2 text-[12px] text-ink-3">Used when a line has no concentration.</p>
        </div>
      {/if}
      <div class="mt-3 text-[13px]">
        {#if items.length}
          <span class="font-medium">{fmtInt(items.length)} perturbations ready</span>
        {:else if text.trim()}
          <span class="text-ink-2">No valid perturbations yet</span>
        {/if}
        {#if errors.length}
          <ul class="mt-2 max-h-32 space-y-0.5 overflow-y-auto text-[12.5px] text-danger">
            {#each errors.slice(0, 50) as e}<li>{e}</li>{/each}
          </ul>
        {/if}
      </div>
    </section>

    <section class="mt-8 grid grid-cols-2 gap-x-6 gap-y-5">
      <div>
        <label class="label" for="tgene">Rank results by a gene (optional)</label>
        <GeneSearch id="tgene" bind:value={target} placeholder="e.g. GPNMB" />
        <p class="mt-1.5 text-[12px] text-ink-3">Perturbations are sorted by this gene's predicted fold change.</p>
      </div>
      <div>
        <div class="label">Replicates per perturbation</div>
        <div class="seg" role="group" aria-label="Replicates">
          {#each [1, 2, 4] as n}<button aria-pressed={replicates === n} onclick={() => (replicates = n)}>{n}</button>{/each}
        </div>
      </div>
      <div>
        <label class="label" for="fseed">Seed (optional)</label>
        <input id="fseed" class="field num" placeholder="Random per perturbation" bind:value={fixedSeed} />
        <p class="mt-1.5 text-[12px] text-ink-3">A fixed seed makes the whole screen reproducible.</p>
      </div>
    </section>

    <div class="mt-10 flex items-center gap-4 border-t border-line pt-6">
      <button class="btn btn-primary" disabled={!items.length || !controlId || busy} onclick={create}>
        <Icon name="play" size={13} /> Start screen
      </button>
      {#if items.length}
        <p class="text-[13px] text-ink-2">
          About {fmtDuration(estimate)} with {slots} parallel slots. You can keep working while it runs.
        </p>
      {/if}
    </div>
  </div>
</div>
