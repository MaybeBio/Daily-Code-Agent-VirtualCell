<script lang="ts">
  import { goto } from "$app/navigation";
  import { openPath } from "@tauri-apps/plugin-opener";
  import { api, errText, type RunSummary, type ScreenInfo } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { KIND_LABEL } from "$lib/format";
  import Icon, { type IconName } from "./Icon.svelte";
  import StatusIcon from "./StatusIcon.svelte";

  type Item = {
    id: string;
    group: string;
    label: string;
    detail?: string;
    icon?: IconName;
    status?: string;
    keys?: string;
    run: () => unknown;
  };

  let query = $state("");
  let active = $state(0);
  let runs = $state<RunSummary[]>([]);
  let screens = $state<ScreenInfo[]>([]);
  let input = $state<HTMLInputElement>();
  let list = $state<HTMLDivElement>();

  $effect(() => {
    if (!app.paletteOpen) return;
    query = "";
    active = 0;
    queueMicrotask(() => input?.focus());
    api.listRuns({ limit: 40, include_screens: true }).then((p) => (runs = p.runs)).catch(() => {});
    api.listScreens().then((s) => (screens = s)).catch(() => {});
  });

  function close() {
    app.paletteOpen = false;
  }

  async function engine(action: "start" | "stop") {
    try {
      if (action === "start") await api.engineStart();
      else await api.engineStop();
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  const base = $derived<Item[]>([
    { id: "go-predict", group: "Navigate", label: "Go to Predict", icon: "well", keys: "G P", run: () => goto("/") },
    { id: "go-screens", group: "Navigate", label: "Go to Screens", icon: "plate", keys: "G S", run: () => goto("/screens") },
    { id: "go-history", group: "Navigate", label: "Go to History", icon: "notebook", keys: "G H", run: () => goto("/history") },
    { id: "go-settings", group: "Navigate", label: "Go to Settings", icon: "sliders", keys: "G ,", run: () => goto("/settings") },
    { id: "new-pred", group: "Actions", label: "New prediction", icon: "plus", keys: "C", run: () => goto("/") },
    { id: "new-screen", group: "Actions", label: "New screen", icon: "plate", run: () => goto("/screens/new") },
    {
      id: "theme",
      group: "Actions",
      label: app.resolvedTheme === "dark" ? "Switch to light mode" : "Switch to dark mode",
      icon: app.resolvedTheme === "dark" ? "sun" : "moon",
      keys: "Ctrl Shift L",
      run: () => app.toggleTheme(),
    },
    { id: "theme-system", group: "Actions", label: "Match system theme", icon: "monitor", run: () => app.setTheme("system") },
    app.engine.state === "ready" || app.engine.state === "starting"
      ? { id: "engine-stop", group: "Actions", label: "Stop engine", icon: "stop", run: () => engine("stop") }
      : { id: "engine-start", group: "Actions", label: "Start engine", icon: "bolt", run: () => engine("start") },
    { id: "reinstall", group: "Actions", label: "Install or repair engine and model", icon: "download", run: () => goto("/install") },
    {
      id: "data",
      group: "Actions",
      label: "Open library folder",
      icon: "folder",
      run: async () => openPath((await api.appInfo()).data_dir),
    },
  ]);

  const items = $derived.by(() => {
    const q = query.trim().toLowerCase();
    const terms = q.split(/\s+/).filter(Boolean);
    const match = (s: string) => terms.every((t) => s.toLowerCase().includes(t));
    const out: Item[] = base.filter((i) => !q || match(i.label));
    const screenItems: Item[] = screens.map((s) => ({
      id: `screen-${s.id}`,
      group: "Screens",
      label: s.name,
      detail: `${s.done}/${s.total}`,
      status: s.status === "active" && s.done + s.failed + s.cancelled < s.total ? "running" : s.status === "cancelled" ? "cancelled" : "done",
      run: () => goto(`/screens/${s.id}`),
    }));
    const runItems: Item[] = runs.map((r) => ({
      id: `run-${r.id}`,
      group: "Runs",
      label: r.label,
      detail: `${KIND_LABEL[r.kind]}, ${app.datasetTitle(r.dataset)}`,
      status: r.status,
      run: () => goto(`/runs/${r.id}`),
    }));
    const extra = [...screenItems, ...runItems].filter((i) => (q ? match(`${i.label} ${i.detail ?? ""}`) : true));
    return [...out, ...extra.slice(0, q ? 30 : 8)];
  });

  const groups = $derived.by(() => {
    const g: { name: string; items: { item: Item; index: number }[] }[] = [];
    items.forEach((item, index) => {
      let grp = g.find((x) => x.name === item.group);
      if (!grp) g.push((grp = { name: item.group, items: [] }));
      grp.items.push({ item, index });
    });
    return g;
  });

  function choose(i: Item | undefined) {
    if (!i) return;
    close();
    i.run();
  }

  function onkeydown(e: KeyboardEvent) {
    if (e.key === "Escape") {
      close();
    } else if (e.key === "ArrowDown") {
      active = Math.min(items.length - 1, active + 1);
      e.preventDefault();
    } else if (e.key === "ArrowUp") {
      active = Math.max(0, active - 1);
      e.preventDefault();
    } else if (e.key === "Enter") {
      choose(items[active]);
      e.preventDefault();
    } else return;
    queueMicrotask(() => list?.querySelector(`[data-i="${active}"]`)?.scrollIntoView({ block: "nearest" }));
  }
</script>

{#if app.paletteOpen}
  <div class="fixed inset-0 z-50 flex items-start justify-center bg-black/40 pt-[14vh] backdrop-blur-[2px]" role="presentation" onclick={close}>
    <div
      class="flex max-h-[60vh] w-[620px] flex-col overflow-hidden rounded-xl border border-line-strong bg-raised shadow-[var(--shadow-pop)]"
      role="dialog"
      aria-modal="true"
      aria-label="Command palette"
      tabindex="-1"
      onclick={(e) => e.stopPropagation()}
      {onkeydown}
    >
      <div class="flex items-center gap-2.5 border-b border-line px-4">
        <Icon name="search" size={16} class="text-ink-3" />
        <input
          bind:this={input}
          bind:value={query}
          oninput={() => (active = 0)}
          class="h-12 flex-1 bg-transparent text-[14px] outline-none placeholder:text-ink-3"
          placeholder="Type a command, or search runs and screens"
          aria-label="Command"
          role="combobox"
          aria-expanded="true"
          aria-controls="palette-list"
        />
        <span class="kbd">Esc</span>
      </div>
      <div class="overflow-y-auto p-1.5" bind:this={list} id="palette-list" role="listbox">
        {#each groups as g}
          <div class="px-2.5 pt-2 pb-1 text-[11.5px] font-medium text-ink-3">{g.name}</div>
          {#each g.items as { item, index }}
            <button
              data-i={index}
              role="option"
              aria-selected={index === active}
              class="flex h-9 w-full items-center gap-2.5 rounded-md px-2.5 text-left text-[13px] {index === active ? 'bg-hover text-ink' : 'text-ink-2'}"
              onmouseenter={() => (active = index)}
              onclick={() => choose(item)}
            >
              {#if item.status}
                <StatusIcon status={item.status} />
              {:else if item.icon}
                <Icon name={item.icon} size={15} class="text-ink-3" />
              {/if}
              <span class="truncate">{item.label}</span>
              {#if item.detail}<span class="truncate text-[12px] text-ink-3">{item.detail}</span>{/if}
              {#if item.keys}<span class="kbd ml-auto">{item.keys}</span>{/if}
            </button>
          {/each}
        {:else}
          <div class="px-3 py-6 text-center text-[13px] text-ink-3">Nothing matches "{query}"</div>
        {/each}
      </div>
    </div>
  </div>
{/if}
