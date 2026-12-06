<script lang="ts">
  import { scaleLinear } from "d3-scale";
  import type { ComparePoint } from "$lib/api";
  import { fmtLfc } from "$lib/format";

  let { points, labelA, labelB }: { points: ComparePoint[]; labelA: string; labelB: string } = $props();

  let w = $state(640);
  const H = 460;
  const M = { l: 52, r: 16, t: 12, b: 44 };

  const ext = $derived.by(() => {
    let m = 0.1;
    for (const p of points) m = Math.max(m, Math.abs(p.lfc_a), Math.abs(p.lfc_b));
    return m * 1.06;
  });
  const x = $derived(scaleLinear().domain([-ext, ext]).range([M.l, w - M.r]).nice());
  const y = $derived(scaleLinear().domain([-ext, ext]).range([H - M.b, M.t]).nice());

  type Cls = "up" | "down" | "other";
  const cls = (p: ComparePoint): Cls =>
    p.dir_a === 1 && p.dir_b === 1 ? "up" : p.dir_a === -1 && p.dir_b === -1 ? "down" : "other";
  // Draw neutral points first so agreeing calls sit on top.
  const ordered = $derived([...points].sort((a, b) => (cls(a) === "other" ? -1 : 0) - (cls(b) === "other" ? -1 : 0)));
  const counts = $derived({
    up: points.filter((p) => cls(p) === "up").length,
    down: points.filter((p) => cls(p) === "down").length,
    other: points.filter((p) => cls(p) === "other").length,
  });

  const FILL: Record<Cls, string> = { up: "var(--c-up)", down: "var(--c-down)", other: "var(--c-ink-3)" };

  let hover = $state<ComparePoint | null>(null);
  let mouse = $state({ x: 0, y: 0 });
  function onmove(e: MouseEvent) {
    const r = (e.currentTarget as SVGElement).getBoundingClientRect();
    const mx = e.clientX - r.left;
    const my = e.clientY - r.top;
    let best: ComparePoint | null = null;
    let bd = 24 * 24; // nearest point within 24px
    for (const p of points) {
      const dx = x(p.lfc_a) - mx;
      const dy = y(p.lfc_b) - my;
      const d2 = dx * dx + dy * dy;
      if (d2 < bd) {
        bd = d2;
        best = p;
      }
    }
    hover = best;
    mouse = { x: e.clientX, y: e.clientY };
  }
</script>

<div bind:clientWidth={w}>
  <div class="mb-3 flex flex-wrap gap-4 text-[12.5px] text-ink-2">
    <span class="flex items-center gap-1.5"><span class="dot bg-up"></span>Induced in both <span class="num text-ink-3">{counts.up}</span></span>
    <span class="flex items-center gap-1.5"><span class="dot bg-down"></span>Repressed in both <span class="num text-ink-3">{counts.down}</span></span>
    <span class="flex items-center gap-1.5"><span class="dot bg-ink-3"></span>Called in one run or in opposite directions <span class="num text-ink-3">{counts.other}</span></span>
  </div>
  <svg width={w} height={H} role="img" aria-label="Log fold change in {labelA} against {labelB}" onmousemove={onmove} onmouseleave={() => (hover = null)}>
    {#each x.ticks(6) as t}
      <line x1={x(t)} x2={x(t)} y1={M.t} y2={H - M.b} stroke={t === 0 ? "var(--c-line-strong)" : "var(--c-grid)"} />
      <text x={x(t)} y={H - M.b + 16} text-anchor="middle" class="num fill-[var(--c-ink-2)] text-[11px]">{t}</text>
    {/each}
    {#each y.ticks(6) as t}
      <line x1={M.l} x2={w - M.r} y1={y(t)} y2={y(t)} stroke={t === 0 ? "var(--c-line-strong)" : "var(--c-grid)"} />
      <text x={M.l - 8} y={y(t) + 4} text-anchor="end" class="num fill-[var(--c-ink-2)] text-[11px]">{t}</text>
    {/each}
    <line x1={x(-ext)} y1={y(-ext)} x2={x(ext)} y2={y(ext)} stroke="var(--c-line-strong)" />
    <text x={(M.l + w - M.r) / 2} y={H - 6} text-anchor="middle" class="fill-[var(--c-ink-2)] text-[12px]">LFC, {labelA}</text>
    <text transform="translate(14 {(M.t + H - M.b) / 2}) rotate(-90)" text-anchor="middle" class="fill-[var(--c-ink-2)] text-[12px]">LFC, {labelB}</text>
    {#each ordered as p}
      <circle cx={x(p.lfc_a)} cy={y(p.lfc_b)} r="3.5" fill={FILL[cls(p)]} fill-opacity={cls(p) === "other" ? 0.45 : 0.85} />
    {/each}
    {#if hover}
      <circle cx={x(hover.lfc_a)} cy={y(hover.lfc_b)} r="6" fill={FILL[cls(hover)]} stroke="var(--c-surface)" stroke-width="2" />
    {/if}
  </svg>
  {#if hover}
    <div class="pointer-events-none fixed z-40 rounded-xl bg-raised px-3 py-2 text-[12.5px] shadow-[var(--shadow-pop)]" style="left:{mouse.x + 14}px; top:{mouse.y + 12}px">
      <div class="gene text-[14px] font-medium">{hover.gene}</div>
      <div class="grid grid-cols-[auto_auto] gap-x-4 text-ink-2">
        <span>{labelA}</span><span class="num text-right text-ink">{fmtLfc(hover.lfc_a, 3)}</span>
        <span>{labelB}</span><span class="num text-right text-ink">{fmtLfc(hover.lfc_b, 3)}</span>
      </div>
    </div>
  {/if}
</div>
