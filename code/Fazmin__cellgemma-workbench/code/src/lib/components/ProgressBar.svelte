<script lang="ts">
  // Thin segmented bar (part-to-whole): done / running / failed / remaining.
  let { total, done, running, failed }: { total: number; done: number; running: number; failed: number } = $props();
  const pct = (n: number) => (total > 0 ? (n / total) * 100 : 0);
</script>

<div
  class="flex h-2 w-full gap-[2px] overflow-hidden rounded-full bg-sunken"
  role="img"
  aria-label="{done} done, {running} running, {failed} failed or cancelled, {total - done - running - failed} waiting"
>
  {#if done}<div class="h-full rounded-full bg-accent" style="width:{pct(done)}%"></div>{/if}
  {#if running}<div class="h-full animate-pulse rounded-full bg-ink-3" style="width:{pct(running)}%"></div>{/if}
  {#if failed}<div class="h-full rounded-full bg-danger/70" style="width:{pct(failed)}%"></div>{/if}
</div>
