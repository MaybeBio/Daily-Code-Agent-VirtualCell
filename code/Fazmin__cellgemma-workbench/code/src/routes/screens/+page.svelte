<script lang="ts">
  import { onMount } from "svelte";
  import { api, on, type ScreenInfo } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { fmtInt, fmtWhen } from "$lib/format";
  import Icon from "$lib/components/Icon.svelte";
  import StatusIcon from "$lib/components/StatusIcon.svelte";

  let screens = $state<ScreenInfo[] | null>(null);

  async function load() {
    screens = await api.listScreens();
  }

  onMount(() => {
    load();
    let t: ReturnType<typeof setTimeout>;
    const off = on<{ screen_id: number | null }>("run-finished", (p) => {
      if (p.screen_id == null) return;
      clearTimeout(t);
      t = setTimeout(load, 400);
    });
    return off;
  });

  const finished = (s: ScreenInfo) => s.done + s.failed + s.cancelled === s.total;
  const status = (s: ScreenInfo) =>
    s.status === "paused" ? "paused" : s.status === "cancelled" ? "cancelled" : finished(s) ? "done" : "running";
  const statusText = (s: ScreenInfo) =>
    s.status === "paused" ? "Paused" : s.status === "cancelled" ? "Cancelled" : finished(s) ? "Finished" : s.running ? "Running" : "Waiting";
</script>

<div class="min-h-0 flex-1 overflow-y-auto">
  <div class="flex items-end justify-between px-10 pt-8 pb-5">
    <div>
      <h1 class="title-serif text-[34px]">Screens</h1>
      <p class="mt-1 text-[13.5px] text-ink-2">Batches of perturbations against one control cell.</p>
    </div>
    <a href="/screens/new" class="btn btn-primary"><Icon name="plus" size={15} /> New screen</a>
  </div>
  {#if screens && screens.length === 0}
    <div class="mx-auto mt-16 max-w-[460px] text-center">
      <div class="mx-auto mb-5 flex size-12 items-center justify-center rounded-xl border border-line bg-raised text-ink-2">
        <Icon name="plate" size={22} />
      </div>
      <h2 class="title-serif text-[24px]">No screens yet</h2>
      <p class="mt-2 text-[13px] text-ink-2">
        Paste compounds with SMILES, or gene symbols for knockdowns, and each one is queued as a prediction against
        the same control cell. Add a gene of interest to rank the whole screen by its predicted response.
      </p>
      <a href="/screens/new" class="btn btn-primary mt-5"><Icon name="plus" size={13} /> New screen</a>
    </div>
  {:else if screens}
    <div class="mx-10 flex h-9 items-center gap-3 border-y border-line px-3 text-[12px] text-ink-3">
      <span class="w-4"></span>
      <span class="flex-1">Name</span>
      <span class="w-48">Progress</span>
      <span class="w-24 text-right">Status</span>
      <span class="w-24 text-right">Created</span>
    </div>
    {#each screens as s (s.id)}
      <a href="/screens/{s.id}" class="row mx-10">
        <StatusIcon status={status(s)} progress={s.total ? s.done / s.total : 0} />
        <div class="min-w-0 flex-1">
          <span class="truncate font-medium text-ink">{s.name}</span>
          <span class="ml-2 truncate text-[12px] text-ink-3">
            {app.datasetTitle(s.dataset)}, {s.control_label}{#if s.target_gene}, ranked by <span class="gene">{s.target_gene}</span>{/if}
          </span>
        </div>
        <div class="flex w-48 items-center gap-2.5">
          <div class="h-1 flex-1 overflow-hidden rounded-full bg-sunken">
            <div class="h-full rounded-full bg-accent" style="width:{s.total ? (s.done / s.total) * 100 : 0}%"></div>
          </div>
          <span class="num w-14 text-right text-[12px] text-ink-2">{fmtInt(s.done)}/{fmtInt(s.total)}</span>
        </div>
        <span class="w-24 text-right text-[12px] text-ink-2">{statusText(s)}</span>
        <span class="w-24 text-right text-[12px] text-ink-3">{fmtWhen(s.created_at)}</span>
      </a>
    {/each}
  {/if}
</div>
