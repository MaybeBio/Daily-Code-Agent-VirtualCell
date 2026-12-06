<script lang="ts">
  import { goto } from "$app/navigation";
  import { app } from "$lib/app.svelte";
  import BrandMark from "./BrandMark.svelte";
  import Icon from "./Icon.svelte";
  import WindowControls from "./WindowControls.svelte";

  let { minimal = false }: { minimal?: boolean } = $props();

  const engineText = $derived.by(() => {
    const e = app.engine;
    if (e.state === "ready") {
      const busy = app.queue.running.length;
      if (busy > 0) return `Running ${busy} of ${e.slots}`;
      return app.queue.queued > 0 ? `${app.queue.queued} queued` : "Engine ready";
    }
    if (e.state === "starting") return "Loading model";
    if (e.state === "error") return "Engine error";
    return "Engine stopped";
  });

  const dotClass = $derived(
    app.engine.state === "ready"
      ? app.queue.running.length > 0
        ? "bg-up animate-pulse"
        : "bg-ok"
      : app.engine.state === "starting"
        ? "bg-down animate-pulse"
        : app.engine.state === "error"
          ? "bg-danger"
          : "bg-ink-3",
  );

  const vram = $derived(
    app.engine.vram_used_mb != null && app.engine.vram_total_mb
      ? `${(app.engine.vram_used_mb / 1024).toFixed(1)} / ${(app.engine.vram_total_mb / 1024).toFixed(0)} GB`
      : null,
  );
</script>

<header class="relative flex h-10 shrink-0 items-stretch select-none" data-tauri-drag-region>
  <div class="flex w-[72px] items-center justify-center" data-tauri-drag-region>
    <BrandMark />
  </div>
  <div class="flex items-center gap-3 pl-1" data-tauri-drag-region>
    <span class="text-[13px] font-semibold tracking-[-0.01em]" data-tauri-drag-region>CellGemma Workbench</span>
  </div>

  {#if !minimal}
    <!-- Linear-style command entry -->
    <div class="pointer-events-none absolute inset-y-0 left-1/2 flex -translate-x-1/2 items-center">
      <button
        class="pointer-events-auto flex h-7 w-[340px] items-center gap-2 rounded-lg border border-line bg-surface px-2.5 text-[12.5px] text-ink-3 hover:border-line-strong hover:text-ink-2"
        onclick={() => (app.paletteOpen = true)}
      >
        <Icon name="search" size={14} />
        <span class="flex-1 text-left">Search or jump to</span>
        <span class="kbd">Ctrl K</span>
      </button>
    </div>
  {/if}

  <div class="flex-1" data-tauri-drag-region></div>

  {#if !minimal}
    <button
      class="my-1.5 mr-2 flex items-center gap-2 rounded-full border border-line bg-surface px-3 text-[12px] text-ink-2 hover:border-line-strong hover:text-ink"
      onclick={() => goto("/settings")}
      title={app.engine.message || engineText}
    >
      <span class="dot {dotClass}"></span>
      <span>{engineText}</span>
      {#if vram && app.engine.state === "ready"}
        <span class="num text-ink-3">{vram}</span>
      {/if}
    </button>
  {/if}

  <div class="seg my-1.5 mr-2 !p-[2px]" role="group" aria-label="Colour theme">
    <button class="!h-6 !px-1.5" aria-pressed={app.resolvedTheme === "light"} aria-label="Light mode" title="Light mode (Ctrl Shift L)" onclick={() => app.setTheme("light")}>
      <Icon name="sun" size={14} />
    </button>
    <button class="!h-6 !px-1.5" aria-pressed={app.resolvedTheme === "dark"} aria-label="Dark mode" title="Dark mode (Ctrl Shift L)" onclick={() => app.setTheme("dark")}>
      <Icon name="moon" size={14} />
    </button>
  </div>

  <WindowControls />
</header>
