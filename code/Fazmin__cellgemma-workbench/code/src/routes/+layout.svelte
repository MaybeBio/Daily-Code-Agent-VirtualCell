<script lang="ts">
  import "../app.css";
  import { onMount } from "svelte";
  import { goto } from "$app/navigation";
  import { page } from "$app/state";
  import { api } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import Titlebar from "$lib/components/Titlebar.svelte";
  import Sidebar from "$lib/components/Sidebar.svelte";
  import CommandPalette from "$lib/components/CommandPalette.svelte";

  let { children } = $props();
  let booted = $state(false);

  onMount(async () => {
    await app.init();
    const s = await api.setupStatus();
    if (s.installing || !s.assets_ready || !s.server_ok || !s.model_ok) {
      if (!page.url.pathname.startsWith("/install")) await goto("/install");
    }
    booted = true;
  });

  const bare = $derived(page.url.pathname.startsWith("/install"));

  // Linear-style shortcuts: Ctrl+K palette, Ctrl+Shift+L theme, "G then P/S/H/," to navigate, C for a new prediction.
  let pendingG = 0;
  function onkeydown(e: KeyboardEvent) {
    const typing = (e.target as HTMLElement)?.closest?.("input, textarea, select, [contenteditable]");
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "k") {
      if (!bare) app.paletteOpen = !app.paletteOpen;
      e.preventDefault();
      return;
    }
    if ((e.ctrlKey || e.metaKey) && e.shiftKey && e.key.toLowerCase() === "l") {
      app.toggleTheme();
      e.preventDefault();
      return;
    }
    if (typing || e.ctrlKey || e.metaKey || e.altKey || app.paletteOpen || bare) return;
    const k = e.key.toLowerCase();
    if (pendingG && Date.now() - pendingG < 1200) {
      pendingG = 0;
      const to = { p: "/", s: "/screens", h: "/history", ",": "/settings" }[k];
      if (to) {
        goto(to);
        e.preventDefault();
      }
      return;
    }
    if (k === "g") pendingG = Date.now();
    else if (k === "c") goto("/");
  }
</script>

<svelte:window {onkeydown} />

<div class="flex h-screen flex-col bg-page text-ink">
  <Titlebar minimal={bare} />
  <div class="flex min-h-0 flex-1">
    {#if !bare}
      <Sidebar />
    {/if}
    <main class="flex min-w-0 flex-1 flex-col overflow-hidden {bare ? '' : 'rounded-tl-2xl border-t border-l border-line bg-surface'}">
      {#if booted}
        {@render children()}
      {/if}
    </main>
  </div>
</div>

<CommandPalette />

<div class="pointer-events-none fixed right-5 bottom-5 z-50 flex flex-col items-end gap-2" aria-live="polite">
  {#each app.toasts as t (t.id)}
    <div
      class="pointer-events-auto flex max-w-[420px] items-center gap-2 rounded-xl bg-raised px-4 py-2.5 text-[13px] shadow-[var(--shadow-pop)]
        {t.tone === 'error' ? 'text-danger' : 'text-ink'}"
    >
      {#if t.tone === "ok"}<span class="dot bg-ok"></span>{:else if t.tone === "error"}<span class="dot bg-danger"></span>{/if}
      {t.text}
    </div>
  {/each}
</div>
