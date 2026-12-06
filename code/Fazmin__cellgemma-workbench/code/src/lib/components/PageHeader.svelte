<script lang="ts">
  // Linear-style breadcrumb toolbar for detail pages.
  import type { Snippet } from "svelte";

  let {
    crumbs,
    actions,
  }: {
    crumbs: { label: string; href?: string }[];
    actions?: Snippet;
  } = $props();
</script>

<div class="flex h-12 shrink-0 items-center gap-3 border-b border-line px-6">
  <nav class="flex min-w-0 flex-1 items-center gap-1 text-[13px]" aria-label="Breadcrumb">
    {#each crumbs as c, i}
      {#if i > 0}<span class="text-ink-3">/</span>{/if}
      {#if c.href && i < crumbs.length - 1}
        <a href={c.href} class="truncate rounded-md px-1.5 py-0.5 text-ink-2 hover:bg-sunken hover:text-ink">{c.label}</a>
      {:else}
        <span class="truncate px-1.5 font-medium text-ink">{c.label}</span>
      {/if}
    {/each}
  </nav>
  {#if actions}
    <div class="flex items-center gap-1.5">{@render actions()}</div>
  {/if}
</div>
