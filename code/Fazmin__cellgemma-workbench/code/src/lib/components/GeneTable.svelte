<script lang="ts">
  import type { GeneCall } from "$lib/api";
  import { fmtLfc } from "$lib/format";
  import Icon from "./Icon.svelte";

  let { calls, replicates = 1 }: { calls: GeneCall[]; replicates?: number } = $props();

  type Key = "rank" | "gene" | "lfc" | "residual" | "pred_expr" | "support";
  let sortKey = $state<Key>("rank");
  let asc = $state(true);
  let q = $state("");
  let dir = $state<0 | 1 | -1>(0);

  const rows = $derived.by(() => {
    const needle = q.trim().toUpperCase();
    let r = calls.filter((c) => (dir === 0 || c.direction === dir) && (!needle || c.gene.includes(needle)));
    const k = sortKey;
    const sign = asc ? 1 : -1;
    r = [...r].sort((a, b) => {
      if (k === "gene") return sign * a.gene.localeCompare(b.gene);
      if (k === "rank") return sign * (a.rank - b.rank || b.direction - a.direction);
      return sign * ((a[k] as number) - (b[k] as number));
    });
    return r;
  });

  function sortBy(k: Key) {
    if (sortKey === k) asc = !asc;
    else {
      sortKey = k;
      asc = k === "rank" || k === "gene";
    }
  }

  // Minimal windowing: fixed 30px rows.
  const ROW = 30;
  let scrollTop = $state(0);
  let viewH = $state(480);
  const start = $derived(Math.max(0, Math.floor(scrollTop / ROW) - 8));
  const end = $derived(Math.min(rows.length, Math.ceil((scrollTop + viewH) / ROW) + 8));

  const cols = $derived(
    [
      { k: "rank" as Key, label: "Rank", cls: "w-16 text-right" },
      { k: "gene" as Key, label: "Gene", cls: "flex-1 text-left" },
      ...(replicates > 1 ? [{ k: "support" as Key, label: "Support", cls: "w-24 text-right" }] : []),
      { k: "residual" as Key, label: "Residual", cls: "w-28 text-right" },
      { k: "pred_expr" as Key, label: "Predicted", cls: "w-28 text-right" },
      { k: "lfc" as Key, label: "LFC", cls: "w-28 text-right" },
    ],
  );
</script>

<div class="flex flex-col">
  <div class="mb-3 flex items-center gap-3">
    <div class="relative w-64">
      <Icon name="search" size={15} class="absolute top-1/2 left-2.5 -translate-y-1/2 text-ink-3" />
      <input class="field pl-8" placeholder="Filter genes" bind:value={q} aria-label="Filter genes" />
    </div>
    <div class="seg" role="group" aria-label="Direction">
      <button aria-pressed={dir === 0} onclick={() => (dir = 0)}>All</button>
      <button aria-pressed={dir === 1} onclick={() => (dir = 1)}>Induced</button>
      <button aria-pressed={dir === -1} onclick={() => (dir = -1)}>Repressed</button>
    </div>
    <span class="ml-auto text-[12.5px] text-ink-3 num">{rows.length.toLocaleString()} genes</span>
  </div>

  <div class="overflow-hidden rounded-xl border border-line" role="table" aria-rowcount={rows.length}>
    <div class="flex h-9 items-center gap-2 border-b border-line bg-sunken/60 px-3 text-[12px] font-medium text-ink-2" role="row">
      {#each cols as c}
        <button class="{c.cls} flex items-center gap-1 {c.cls.includes('right') ? 'justify-end' : ''} hover:text-ink" role="columnheader" onclick={() => sortBy(c.k)}>
          {c.label}
          {#if sortKey === c.k}<span class="text-ink-3">{asc ? "↑" : "↓"}</span>{/if}
        </button>
      {/each}
    </div>
    <div
      class="relative max-h-[520px] overflow-y-auto"
      bind:clientHeight={viewH}
      onscroll={(e) => (scrollTop = (e.currentTarget as HTMLElement).scrollTop)}
    >
      <div style="height:{rows.length * ROW}px" class="relative">
        {#each rows.slice(start, end) as c, i (c.gene)}
          <div
            class="absolute right-0 left-0 flex items-center gap-2 border-b border-line/60 px-3 text-[13px]"
            style="top:{(start + i) * ROW}px; height:{ROW}px"
            role="row"
          >
            <span class="num w-16 text-right text-ink-3">{Math.round(c.rank) + 1}</span>
            <span class="flex flex-1 items-center gap-2">
              <span class="dot {c.direction > 0 ? 'bg-up' : 'bg-down'}" aria-hidden="true"></span>
              <span class="gene">{c.gene}</span>
              <span class="sr-only">{c.direction > 0 ? "induced" : "repressed"}</span>
            </span>
            {#if replicates > 1}
              <span class="num w-24 text-right text-ink-2">{Math.round(c.support * replicates)}/{replicates}</span>
            {/if}
            <span class="num w-28 text-right text-ink-2">{fmtLfc(c.residual, 3)}</span>
            <span class="num w-28 text-right text-ink-2">{c.pred_expr.toFixed(3)}</span>
            <span class="num w-28 text-right">{fmtLfc(c.lfc, 3)}</span>
          </div>
        {/each}
      </div>
      {#if rows.length === 0}
        <div class="px-3 py-8 text-center text-[13px] text-ink-3">No genes match this filter.</div>
      {/if}
    </div>
  </div>
</div>
