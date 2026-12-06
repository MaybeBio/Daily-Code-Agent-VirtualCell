<script lang="ts" module>
  export type IconName =
    | "well"
    | "plate"
    | "notebook"
    | "sliders"
    | "min"
    | "max"
    | "close"
    | "play"
    | "stop"
    | "star"
    | "star-fill"
    | "download"
    | "search"
    | "chevron-down"
    | "chevron-right"
    | "x"
    | "check"
    | "plus"
    | "copy"
    | "folder"
    | "compare"
    | "retry"
    | "trash"
    | "upload"
    | "pause"
    | "info"
    | "sun"
    | "moon"
    | "monitor"
    | "gpu"
    | "drive"
    | "layers"
    | "bolt"
    | "arrow-right"
    | "external"
    | "dna";
</script>

<script lang="ts">
  let { name, size = 16, class: cls = "" }: { name: IconName; size?: number; class?: string } = $props();
</script>

<svg
  width={size}
  height={size}
  viewBox="0 0 24 24"
  fill="none"
  stroke="currentColor"
  stroke-width="1.6"
  stroke-linecap="round"
  stroke-linejoin="round"
  class="shrink-0 {cls}"
  aria-hidden="true"
>
  {#if name === "well"}
    <circle cx="12" cy="12" r="8" />
    <circle cx="12" cy="12" r="3" fill="currentColor" stroke="none" />
  {:else if name === "plate"}
    <rect x="3" y="5" width="18" height="14" rx="2.5" />
    {#each [7.5, 12, 16.5] as x}
      {#each [9.5, 14.5] as y}
        <circle cx={x} cy={y} r="1.4" fill="currentColor" stroke="none" />
      {/each}
    {/each}
  {:else if name === "notebook"}
    <rect x="5" y="3.5" width="14" height="17" rx="2" />
    <path d="M9 8h6M9 12h6M9 16h3" />
  {:else if name === "sliders"}
    <path d="M5 7h9M18 7h1M5 17h3M12 17h7" />
    <circle cx="16" cy="7" r="2" />
    <circle cx="10" cy="17" r="2" />
  {:else if name === "min"}
    <path d="M6 12h12" />
  {:else if name === "max"}
    <rect x="6" y="6" width="12" height="12" rx="1.5" />
  {:else if name === "close"}
    <path d="M7 7l10 10M17 7 7 17" />
  {:else if name === "play"}
    <path d="M8 5.5v13l10.5-6.5z" fill="currentColor" stroke="none" />
  {:else if name === "stop"}
    <rect x="7" y="7" width="10" height="10" rx="1.5" fill="currentColor" stroke="none" />
  {:else if name === "pause"}
    <path d="M9 6v12M15 6v12" stroke-width="2.4" />
  {:else if name === "star"}
    <path d="m12 4 2.4 5 5.4.6-4 3.7 1.1 5.3L12 15.9l-4.9 2.7 1.1-5.3-4-3.7 5.4-.6z" />
  {:else if name === "star-fill"}
    <path d="m12 4 2.4 5 5.4.6-4 3.7 1.1 5.3L12 15.9l-4.9 2.7 1.1-5.3-4-3.7 5.4-.6z" fill="currentColor" />
  {:else if name === "download"}
    <path d="M12 4v11M7.5 10.5 12 15l4.5-4.5M5 19.5h14" />
  {:else if name === "upload"}
    <path d="M12 15V4M7.5 8.5 12 4l4.5 4.5M5 19.5h14" />
  {:else if name === "search"}
    <circle cx="11" cy="11" r="6" />
    <path d="m19.5 19.5-4-4" />
  {:else if name === "chevron-down"}
    <path d="m6.5 9.5 5.5 5.5 5.5-5.5" />
  {:else if name === "chevron-right"}
    <path d="m9.5 6.5 5.5 5.5-5.5 5.5" />
  {:else if name === "x"}
    <path d="M7.5 7.5l9 9M16.5 7.5l-9 9" />
  {:else if name === "check"}
    <path d="m5.5 12.5 4 4 9-9" />
  {:else if name === "plus"}
    <path d="M12 5.5v13M5.5 12h13" />
  {:else if name === "copy"}
    <rect x="8.5" y="8.5" width="11" height="11" rx="2" />
    <path d="M15.5 8.5V6.5a2 2 0 0 0-2-2h-7a2 2 0 0 0-2 2v7a2 2 0 0 0 2 2h2" />
  {:else if name === "folder"}
    <path d="M3.5 7.5a2 2 0 0 1 2-2h4l2 2h7a2 2 0 0 1 2 2v7a2 2 0 0 1-2 2h-13a2 2 0 0 1-2-2z" />
  {:else if name === "compare"}
    <circle cx="8.5" cy="12" r="5" />
    <circle cx="15.5" cy="12" r="5" />
  {:else if name === "retry"}
    <path d="M5 12a7 7 0 1 0 2.1-5M5 4.5V8h3.5" />
  {:else if name === "trash"}
    <path d="M5 7h14M10 7V5h4v2M7 7l1 12h8l1-12" />
  {:else if name === "info"}
    <circle cx="12" cy="12" r="8.5" />
    <path d="M12 11v5M12 8v.01" />
  {:else if name === "sun"}
    <circle cx="12" cy="12" r="3.8" />
    <path d="M12 3v2M12 19v2M3 12h2M19 12h2M5.6 5.6l1.4 1.4M17 17l1.4 1.4M5.6 18.4 7 17M17 7l1.4-1.4" />
  {:else if name === "moon"}
    <path d="M19.5 14.5A7.5 7.5 0 0 1 9.5 4.5a7.5 7.5 0 1 0 10 10z" />
  {:else if name === "monitor"}
    <rect x="3.5" y="4.5" width="17" height="12" rx="2" />
    <path d="M9 20h6M12 16.5V20" />
  {:else if name === "gpu"}
    <rect x="3.5" y="6.5" width="17" height="11" rx="2" />
    <circle cx="9" cy="12" r="2.5" />
    <path d="M14 10h3.5M14 14h3.5M6.5 17.5v2M17.5 17.5v2" />
  {:else if name === "drive"}
    <rect x="3.5" y="13" width="17" height="6.5" rx="2" />
    <path d="M5.5 13 8 5h8l2.5 8M16.5 16.25h.01" />
  {:else if name === "layers"}
    <path d="m12 4 8.5 4.5L12 13 3.5 8.5z" />
    <path d="m3.5 12.5 8.5 4.5 8.5-4.5M3.5 16.5 12 21l8.5-4.5" />
  {:else if name === "bolt"}
    <path d="M13 3 5.5 13.5H12L11 21l7.5-10.5H12z" />
  {:else if name === "arrow-right"}
    <path d="M5 12h14M13.5 6.5 19 12l-5.5 5.5" />
  {:else if name === "external"}
    <path d="M14 4.5h5.5V10M19.5 4.5 11 13M17 14v4a1.5 1.5 0 0 1-1.5 1.5h-9A1.5 1.5 0 0 1 5 18V9a1.5 1.5 0 0 1 1.5-1.5h4" />
  {:else if name === "dna"}
    <path d="M7 3c0 6 10 6 10 12s-10 6-10 6M17 3c0 6-10 6-10 12M9 6.5h6M8.5 17.5h7M10 10h4" />
  {/if}
</svg>
