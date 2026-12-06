<script lang="ts">
  import { onMount } from "svelte";
  import { goto } from "$app/navigation";
  import { api, on, errText, type RunFilter, type RunSummary } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { KIND_LABEL, fmtDuration, fmtInt, fmtWhen } from "$lib/format";
  import Icon from "$lib/components/Icon.svelte";
  import StatusIcon from "$lib/components/StatusIcon.svelte";

  let filter = $state<RunFilter>({ text: "", dataset: "", kind: "", status: "", starred: false, tag: "", include_screens: false });
  let runs = $state<RunSummary[]>([]);
  let total = $state(0);
  let tags = $state<string[]>([]);
  let selected = $state<number[]>([]);
  const PAGE = 100;

  async function load(append = false) {
    try {
      const page = await api.listRuns({ ...$state.snapshot(filter), limit: PAGE, offset: append ? runs.length : 0 });
      runs = append ? [...runs, ...page.runs] : page.runs;
      total = page.total;
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  let timer: ReturnType<typeof setTimeout>;
  $effect(() => {
    JSON.stringify(filter);
    clearTimeout(timer);
    timer = setTimeout(() => load(), 150);
  });

  onMount(() => {
    api.listTags().then((t) => (tags = t));
    return on("run-finished", () => load());
  });

  function toggle(id: number) {
    selected = selected.includes(id) ? selected.filter((x) => x !== id) : [...selected, id];
  }

  async function removeSelected() {
    if (!confirm(`Delete ${selected.length} run(s)? This cannot be undone.`)) return;
    await api.deleteRuns(selected);
    selected = [];
    load();
    app.refreshRecent();
  }

  const active = $derived(
    [filter.dataset, filter.kind, filter.status, filter.tag].filter(Boolean).length + (filter.starred ? 1 : 0),
  );
</script>

<div class="shrink-0 px-10 pt-8">
  <h1 class="title-serif text-[34px]">History</h1>
  <p class="mt-1 text-[13.5px] text-ink-2">
    {fmtInt(total)} {filter.include_screens ? (total === 1 ? "run" : "runs") : total === 1 ? "single prediction" : "single predictions"}
  </p>
</div>

<div class="mx-10 mt-5 flex shrink-0 flex-wrap items-center gap-1.5 border-y border-line py-2">
  <div class="relative w-60">
    <Icon name="search" size={14} class="absolute top-1/2 left-2.5 -translate-y-1/2 text-ink-3" />
    <input class="field !h-7 pl-8 text-[12.5px]" placeholder="Search runs and notes" bind:value={filter.text} aria-label="Search" />
  </div>
  <select class="field !h-7 !w-auto text-[12.5px]" bind:value={filter.dataset} aria-label="Dataset">
    <option value="">All datasets</option>
    {#each app.datasets as d}<option value={d.name}>{d.title}</option>{/each}
  </select>
  <select class="field !h-7 !w-auto text-[12.5px]" bind:value={filter.kind} aria-label="Type">
    <option value="">All types</option>
    {#each Object.entries(KIND_LABEL) as [k, l]}<option value={k}>{l}</option>{/each}
  </select>
  <select class="field !h-7 !w-auto text-[12.5px]" bind:value={filter.status} aria-label="Status">
    <option value="">Any status</option>
    <option value="done">Done</option>
    <option value="running">Running</option>
    <option value="queued">Queued</option>
    <option value="failed">Failed</option>
    <option value="cancelled">Cancelled</option>
  </select>
  {#if tags.length}
    <select class="field !h-7 !w-auto text-[12.5px]" bind:value={filter.tag} aria-label="Tag">
      <option value="">Any tag</option>
      {#each tags as t}<option value={t}>{t}</option>{/each}
    </select>
  {/if}
  <button class="btn btn-quiet btn-sm !h-7" aria-pressed={filter.starred} onclick={() => (filter.starred = !filter.starred)}>
    <Icon name={filter.starred ? "star-fill" : "star"} size={13} class={filter.starred ? "text-down" : ""} /> Starred
  </button>
  {#if active}
    <button class="btn btn-ghost btn-sm !h-7" onclick={() => (filter = { ...filter, dataset: "", kind: "", status: "", tag: "", starred: false })}>Clear filters</button>
  {/if}
  <label class="ml-auto flex items-center gap-2 text-[12.5px] text-ink-2">
    <input type="checkbox" class="size-3.5 accent-[var(--c-accent)]" bind:checked={filter.include_screens} /> Include screen runs
  </label>
</div>

<div class="relative min-h-0 flex-1 overflow-y-auto px-10">
  {#if runs.length === 0}
    <div class="mx-auto mt-24 max-w-[420px] text-center">
      <div class="mx-auto mb-5 flex size-12 items-center justify-center rounded-xl border border-line bg-raised text-ink-2">
        <Icon name="notebook" size={22} />
      </div>
      <h2 class="title-serif text-[24px]">No runs match</h2>
      <p class="mt-2 text-[13px] text-ink-2">Every prediction is saved here with its prompt, parameters, seed and output.</p>
      <a href="/" class="btn btn-quiet mt-5">Run a prediction</a>
    </div>
  {:else}
    {#each runs as r (r.id)}
      {@const sel = selected.includes(r.id)}
      {@const p = app.progress[r.id]}
      <div class="row group !h-10 {sel ? '!bg-accent-soft' : ''}">
        <input
          type="checkbox"
          class="size-3.5 accent-[var(--c-accent)] {sel || selected.length ? '' : 'opacity-0 group-hover:opacity-100'}"
          checked={sel}
          onchange={() => toggle(r.id)}
          aria-label="Select {r.label}"
        />
        <StatusIcon status={r.status} progress={p ? p.tokens / p.max_tokens : null} />
        <a href="/runs/{r.id}" class="flex min-w-0 flex-1 items-center gap-2">
          <span class="truncate font-medium">{r.label}</span>
          {#if r.starred}<Icon name="star-fill" size={12} class="shrink-0 text-down" />{/if}
          <span class="shrink-0 text-[12px] text-ink-3">{KIND_LABEL[r.kind]}</span>
          {#if r.replicates > 1}<span class="chip shrink-0">{r.replicates} replicates</span>{/if}
          {#each r.tags.slice(0, 3) as t}<span class="chip shrink-0">{t}</span>{/each}
        </a>
        <span class="w-40 truncate text-[12px] text-ink-2">{app.datasetTitle(r.dataset)}</span>
        <span class="w-44 truncate text-[12px] text-ink-2">{r.control_label}</span>
        <span class="num w-28 text-right text-[12px] text-ink-2">{r.n_up != null ? `${fmtInt(r.n_up)} / ${fmtInt(r.n_down)}` : "–"}</span>
        <span class="num w-16 text-right text-[12px] text-ink-3">{fmtDuration(r.duration_ms)}</span>
        <span class="w-24 text-right text-[12px] text-ink-3">{fmtWhen(r.created_at)}</span>
      </div>
    {/each}
    {#if runs.length < total}
      <div class="py-4 text-center">
        <button class="btn btn-quiet btn-sm" onclick={() => load(true)}>Show {Math.min(PAGE, total - runs.length)} more</button>
      </div>
    {/if}
  {/if}

  {#if selected.length}
    <div class="sticky bottom-5 z-20 mx-auto mt-6 flex w-fit items-center gap-1.5 rounded-xl border border-line-strong bg-raised p-1.5 pl-3.5 shadow-[var(--shadow-pop)]">
      <span class="num pr-2 text-[12.5px] text-ink-2">{selected.length} selected</span>
      <button
        class="btn btn-primary btn-sm"
        disabled={selected.length !== 2}
        title={selected.length !== 2 ? "Select exactly two runs" : ""}
        onclick={() => goto(`/compare?a=${selected[0]}&b=${selected[1]}`)}
      >
        <Icon name="compare" size={14} /> Compare
      </button>
      <button class="btn btn-ghost btn-sm text-danger" onclick={removeSelected}><Icon name="trash" size={13} /> Delete</button>
      <button class="btn btn-ghost btn-sm btn-icon" aria-label="Clear selection" onclick={() => (selected = [])}><Icon name="x" size={14} /></button>
    </div>
  {/if}
</div>
