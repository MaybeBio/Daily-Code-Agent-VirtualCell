<script lang="ts">
  import { page } from "$app/state";
  import { app } from "$lib/app.svelte";
  import Icon, { type IconName } from "./Icon.svelte";
  import StatusIcon from "./StatusIcon.svelte";

  const items: { href: string; label: string; icon: IconName; keys: string }[] = [
    { href: "/", label: "Predict", icon: "well", keys: "G P" },
    { href: "/screens", label: "Screens", icon: "plate", keys: "G S" },
    { href: "/history", label: "History", icon: "notebook", keys: "G H" },
    { href: "/settings", label: "Settings", icon: "sliders", keys: "G ," },
  ];

  function active(href: string) {
    const p = page.url.pathname;
    if (href === "/") return p === "/";
    if (href === "/history") return p.startsWith("/history") || p.startsWith("/compare") || p.startsWith("/runs");
    return p.startsWith(href);
  }

  // Live badges: overall progress of running single predictions / screens.
  const runningRuns = $derived(app.recent.filter((r) => r.status === "running"));
  const runProgress = $derived.by(() => {
    const ps = runningRuns.map((r) => app.progress[r.id]).filter(Boolean);
    if (!ps.length) return null;
    return ps.reduce((a, p) => a + p.tokens / p.max_tokens, 0) / ps.length;
  });
  const screenProgress = $derived.by(() => {
    const s = app.activeScreens;
    const total = s.reduce((a, x) => a + x.total, 0);
    return total ? s.reduce((a, x) => a + x.done, 0) / total : null;
  });
</script>

<nav class="flex w-[72px] shrink-0 flex-col items-center gap-1 pt-2" aria-label="Main">
  {#each items as it}
    <a
      href={it.href}
      title="{it.label} ({it.keys})"
      class="group relative flex w-14 flex-col items-center gap-1 rounded-xl py-2 text-[11px] font-medium transition-colors
        {active(it.href) ? 'bg-surface text-ink shadow-[0_0_0_1px_var(--c-line)]' : 'text-ink-3 hover:text-ink'}"
      aria-current={active(it.href) ? "page" : undefined}
    >
      <Icon name={it.icon} size={20} />
      {it.label}
      {#if it.href === "/screens" && app.activeScreens.length}
        <span class="absolute top-1 right-2 rounded-full bg-page p-px" aria-label="Screen running">
          <StatusIcon status="running" progress={screenProgress} size={12} />
        </span>
      {:else if it.href === "/history" && runningRuns.length}
        <span class="absolute top-1 right-2 rounded-full bg-page p-px" aria-label="Prediction running">
          <StatusIcon status="running" progress={runProgress} size={12} />
        </span>
      {/if}
    </a>
  {/each}
</nav>
