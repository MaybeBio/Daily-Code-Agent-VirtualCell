<script lang="ts">
  // Linear-style status glyph, extended with live progress: the ring fills as
  // tokens stream in, then becomes a solid check when the decoder has finished.
  let {
    status,
    progress = null,
    size = 14,
  }: { status: string; progress?: number | null; size?: number } = $props();

  const R = 5.25;
  const C = 2 * Math.PI * R;
  const p = $derived(Math.max(0.04, Math.min(1, progress ?? 0)));
</script>

<svg width={size} height={size} viewBox="0 0 14 14" class="shrink-0" role="img" aria-label={status}>
  {#if status === "queued" || status === "waiting"}
    <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-ink-3)" stroke-width="1.5" stroke-dasharray="1.9 1.6" />
  {:else if status === "running" || status === "active"}
    <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-line-strong)" stroke-width="1.5" />
    {#if progress == null}
      <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-accent)" stroke-width="1.5" stroke-linecap="round"
        stroke-dasharray="{C * 0.28} {C}" class="spin" />
    {:else}
      <circle cx="7" cy="7" r="2.6" fill="none" stroke="var(--c-accent)" stroke-width="5.2"
        stroke-dasharray="{p * 2 * Math.PI * 2.6} {2 * Math.PI * 2.6}" transform="rotate(-90 7 7)" class="fill-anim" />
    {/if}
  {:else if status === "done"}
    <circle cx="7" cy="7" r="6" fill="var(--c-accent)" />
    <path d="m4.4 7.2 1.8 1.8 3.5-3.6" fill="none" stroke="var(--c-accent-ink, #fff)" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round" />
  {:else if status === "failed" || status === "error"}
    <circle cx="7" cy="7" r="6" fill="var(--c-danger)" />
    <path d="M5 5l4 4M9 5 5 9" stroke="#fff" stroke-width="1.5" stroke-linecap="round" />
  {:else if status === "cancelled"}
    <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-ink-3)" stroke-width="1.5" />
    <path d="M4.2 9.8 9.8 4.2" stroke="var(--c-ink-3)" stroke-width="1.5" stroke-linecap="round" />
  {:else if status === "paused"}
    <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-ink-3)" stroke-width="1.5" />
    <path d="M5.8 5v4M8.2 5v4" stroke="var(--c-ink-3)" stroke-width="1.4" stroke-linecap="round" />
  {:else if status === "skipped"}
    <circle cx="7" cy="7" r="6" fill="var(--c-sunken)" stroke="var(--c-line-strong)" />
    <path d="m4.4 7.2 1.8 1.8 3.5-3.6" fill="none" stroke="var(--c-ink-3)" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round" />
  {:else}
    <circle cx="7" cy="7" r={R} fill="none" stroke="var(--c-line-strong)" stroke-width="1.5" />
  {/if}
</svg>

<style>
  .spin {
    transform-origin: 7px 7px;
    animation: spin 0.9s linear infinite;
  }
  .fill-anim {
    transition: stroke-dasharray 300ms ease;
  }
  @keyframes spin {
    to {
      transform: rotate(360deg);
    }
  }
</style>
