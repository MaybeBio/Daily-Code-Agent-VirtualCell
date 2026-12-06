<script lang="ts">
  import { fmtLfc } from "$lib/format";

  let {
    rows,
    genes,
    values,
    onselect,
  }: {
    rows: { id: number; label: string }[];
    genes: string[];
    values: number[]; // row-major [row][gene]
    onselect?: (id: number) => void;
  } = $props();

  const CW = 22;
  const CH = 18;
  const GAP = 2;
  const LABEL_W = 220;
  const HEAD = 72;

  // Symmetric domain at the 95th percentile of |value| so one outlier doesn't wash out the map.
  const m = $derived.by(() => {
    const a = values.map(Math.abs).filter(Number.isFinite).sort((x, y) => x - y);
    return Math.max(1e-3, a[Math.floor(a.length * 0.95)] ?? 1);
  });

  // Diverging: amber ← neutral → azure, mixed in OKLab so both arms stay perceptually even.
  function fill(v: number) {
    const t = Math.min(1, Math.abs(v) / m);
    const pole = v >= 0 ? "var(--c-up)" : "var(--c-down)";
    return `color-mix(in oklab, ${pole} ${Math.round(t * 100)}%, var(--c-mid))`;
  }

  let tip = $state<{ r: number; g: number; x: number; y: number } | null>(null);
  const width = $derived(LABEL_W + genes.length * (CW + GAP));
  const height = $derived(HEAD + rows.length * (CH + GAP));
</script>

<div class="overflow-x-auto">
  <svg {width} {height} role="img" aria-label="Predicted fold change heatmap, {rows.length} perturbations by {genes.length} genes" onmouseleave={() => (tip = null)}>
    {#each genes as g, j}
      <text
        x={LABEL_W + j * (CW + GAP) + CW / 2}
        y={HEAD - 6}
        transform="rotate(-55 {LABEL_W + j * (CW + GAP) + CW / 2} {HEAD - 6})"
        class="gene fill-[var(--c-ink-2)] text-[11.5px]">{g}</text
      >
    {/each}
    {#each rows as r, i}
      <g>
        <text
          x={LABEL_W - 10}
          y={HEAD + i * (CH + GAP) + CH / 2 + 4}
          text-anchor="end"
          class="cursor-pointer fill-[var(--c-ink)] text-[12px] hover:underline"
          role="link"
          tabindex="0"
          onclick={() => onselect?.(r.id)}
          onkeydown={(e) => e.key === "Enter" && onselect?.(r.id)}>{r.label.length > 30 ? r.label.slice(0, 29) + "…" : r.label}</text
        >
        {#each genes as _, j}
          {@const v = values[i * genes.length + j]}
          <rect
            x={LABEL_W + j * (CW + GAP)}
            y={HEAD + i * (CH + GAP)}
            width={CW}
            height={CH}
            rx="3"
            style="fill:{fill(v)}"
            role="presentation"
            onmousemove={(e) => (tip = { r: i, g: j, x: e.clientX, y: e.clientY })}
          />
        {/each}
      </g>
    {/each}
  </svg>

  <div class="mt-3 flex items-center gap-3 text-[12px] text-ink-2">
    <span class="num">{fmtLfc(-m)}</span>
    <div
      class="h-2 w-48 rounded-full"
      style="background: linear-gradient(90deg, var(--c-down), var(--c-mid), var(--c-up))"
      aria-hidden="true"
    ></div>
    <span class="num">{fmtLfc(m)}</span>
    <span class="text-ink-3">Predicted log fold change; colour saturates beyond the 95th percentile.</span>
  </div>

  {#if tip}
    {@const v = values[tip.r * genes.length + tip.g]}
    <div
      class="pointer-events-none fixed z-40 rounded-xl bg-raised px-3 py-2 text-[12.5px] shadow-[var(--shadow-pop)]"
      style="left:{tip.x + 14}px; top:{tip.y + 12}px"
    >
      <div class="font-medium">{rows[tip.r].label}</div>
      <div class="text-ink-2"><span class="gene">{genes[tip.g]}</span> <span class="num text-ink">{fmtLfc(v, 3)}</span></div>
    </div>
  {/if}
</div>
