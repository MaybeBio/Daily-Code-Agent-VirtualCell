<script lang="ts" module>
  export interface BRow {
    gene: string;
    rank: number;
    value: number | null; // null while the decoder has not run yet
    support?: number;
    lfc?: number;
    residual?: number;
    pred?: number;
  }
</script>

<script lang="ts">
  import { fmtLfc } from "$lib/format";

  let {
    up,
    down,
    metric = "LFC",
    rows = 25,
    live = false,
    replicates = 1,
  }: { up: BRow[]; down: BRow[]; metric?: string; rows?: number; live?: boolean; replicates?: number } = $props();

  const upShown = $derived(up.slice(0, rows));
  const downShown = $derived(down.slice(0, rows));
  const n = $derived(Math.max(upShown.length, downShown.length));
  const max = $derived(
    Math.max(1e-6, ...upShown.map((r) => Math.abs(r.value ?? 0)), ...downShown.map((r) => Math.abs(r.value ?? 0))),
  );

  // Bars stay within 82% of their side so the value label at the tip always fits.
  const width = (r: BRow | undefined) => (r && r.value != null ? (Math.abs(r.value) / max) * 82 : 0);
  // A bar whose sign disagrees with the call side is drawn neutral (rare, but honest).
  const agrees = (r: BRow, dir: 1 | -1) => r.value == null || r.value === 0 || Math.sign(r.value) === dir;

  let tip = $state<{ r: BRow; dir: 1 | -1; x: number; y: number } | null>(null);
  function hover(e: MouseEvent, r: BRow | undefined, dir: 1 | -1) {
    tip = r ? { r, dir, x: e.clientX, y: e.clientY } : null;
  }
</script>

<div class="select-none" role="figure" aria-label="Top {rows} induced and repressed genes ranked by CellGemma">
  <div class="grid grid-cols-[1fr_44px_1fr] items-end pb-2 text-[12.5px]">
    <div class="flex items-center justify-end gap-2 pr-[104px] text-ink-2">
      <span class="dot bg-down"></span>
      <span><span class="font-medium text-ink">Repressed</span> <span class="num">{down.length.toLocaleString()}</span></span>
    </div>
    <div class="text-center text-[11px] text-ink-3">rank</div>
    <div class="flex items-center gap-2 pl-[104px] text-ink-2">
      <span class="dot bg-up"></span>
      <span><span class="font-medium text-ink">Induced</span> <span class="num">{up.length.toLocaleString()}</span></span>
    </div>
  </div>

  <div class="relative" role="list" onmouseleave={() => (tip = null)}>
    <!-- baselines -->
    <div class="pointer-events-none absolute inset-y-0 left-[calc(50%-22px-104px)] w-px bg-[var(--c-line-strong)]"></div>
    <div class="pointer-events-none absolute inset-y-0 left-[calc(50%+22px+104px)] w-px bg-[var(--c-line-strong)]"></div>

    {#each Array(n) as _, i}
      {@const d = downShown[i]}
      {@const u = upShown[i]}
      <div class="grid h-6 grid-cols-[1fr_104px_44px_104px_1fr] items-center rounded-md hover:bg-sunken/70" role="listitem">
        <!-- down bar area: grows leftwards from the baseline -->
        <div class="relative h-full" role="presentation" onmousemove={(e) => hover(e, d, -1)}>
          {#if d}
            <div
              class="bar absolute top-1/2 right-0 h-2.5 -translate-y-1/2 rounded-l-[4px] {agrees(d, -1) ? 'bg-down' : 'bg-ink-3/40'}"
              style="width:{live ? 0 : width(d)}%; transition-delay:{i * 14}ms"
            ></div>
            {#if !live && d.value != null}
              <span
                class="num absolute top-1/2 -translate-y-1/2 pr-1.5 text-[11.5px] text-ink-2"
                style="right:{width(d)}%"
              >{fmtLfc(d.value)}</span>
            {/if}
          {/if}
        </div>
        <div class="gene truncate pr-3 text-right text-[13px]" role="presentation" onmousemove={(e) => hover(e, d, -1)}>{d?.gene ?? ""}</div>
        <div class="num text-center text-[11.5px] text-ink-3">{i + 1}</div>
        <div class="gene truncate pl-3 text-[13px]" role="presentation" onmousemove={(e) => hover(e, u, 1)}>{u?.gene ?? ""}</div>
        <div class="relative h-full" role="presentation" onmousemove={(e) => hover(e, u, 1)}>
          {#if u}
            <div
              class="bar absolute top-1/2 left-0 h-2.5 -translate-y-1/2 rounded-r-[4px] {agrees(u, 1) ? 'bg-up' : 'bg-ink-3/40'}"
              style="width:{live ? 0 : width(u)}%; transition-delay:{i * 14}ms"
            ></div>
            {#if !live && u.value != null}
              <span class="num absolute top-1/2 -translate-y-1/2 pl-1.5 text-[11.5px] text-ink-2" style="left:{width(u)}%"
                >{fmtLfc(u.value)}</span
              >
            {/if}
          {/if}
        </div>
      </div>
    {/each}
  </div>

  {#if tip}
    <div
      class="pointer-events-none fixed z-40 min-w-[200px] rounded-xl bg-raised px-3 py-2.5 text-[12.5px] shadow-[var(--shadow-pop)]"
      style="left:{tip.x + 14}px; top:{tip.y + 12}px"
    >
      <div class="mb-1 flex items-center gap-2">
        <span class="dot {tip.dir > 0 ? 'bg-up' : 'bg-down'}"></span>
        <span class="gene text-[14px] font-medium">{tip.r.gene}</span>
        <span class="text-ink-3">{tip.dir > 0 ? "induced" : "repressed"}, rank {Math.round(tip.r.rank) + 1}</span>
      </div>
      <dl class="grid grid-cols-[auto_auto] gap-x-4 gap-y-0.5 text-ink-2">
        {#if tip.r.lfc != null}<dt>Log fold change</dt><dd class="num text-right text-ink">{fmtLfc(tip.r.lfc, 3)}</dd>{/if}
        {#if tip.r.residual != null}<dt>Residual vs mean shift</dt><dd class="num text-right text-ink">{fmtLfc(tip.r.residual, 3)}</dd>{/if}
        {#if tip.r.pred != null}<dt>Predicted expression</dt><dd class="num text-right text-ink">{tip.r.pred.toFixed(3)}</dd>{/if}
        {#if replicates > 1 && tip.r.support != null}
          <dt>Called in replicates</dt><dd class="num text-right text-ink">{Math.round(tip.r.support * replicates)} of {replicates}</dd>
        {/if}
      </dl>
      {#if tip.r.value == null}
        <div class="mt-1 text-ink-3">Values appear when generation finishes.</div>
      {:else if !agrees(tip.r, tip.dir)}
        <div class="mt-1 max-w-[240px] text-ink-3">The {metric} sign differs from the call because of the dataset-wide mean shift.</div>
      {/if}
    </div>
  {/if}
</div>

<style>
  .bar {
    transition: width 520ms cubic-bezier(0.2, 0.7, 0.2, 1);
  }
</style>
