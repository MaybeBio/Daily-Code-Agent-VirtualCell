<script lang="ts">
  import { api, type GeneHit } from "$lib/api";

  let {
    value = $bindable(""),
    placeholder = "Search gene symbol",
    id,
  }: { value: string; placeholder?: string; id?: string } = $props();

  let query = $state(value);
  let hits = $state<GeneHit[]>([]);
  let open = $state(false);
  let active = $state(0);
  let timer: ReturnType<typeof setTimeout> | undefined;
  const listId = `genes-${Math.random().toString(36).slice(2, 8)}`;

  // Sync only when the parent changes `value`; our own writes update `synced` first.
  let synced = value;
  $effect(() => {
    if (value !== synced) {
      synced = value;
      query = value;
    }
  });

  function setValue(v: string) {
    synced = v;
    value = v;
  }

  function search(q: string) {
    clearTimeout(timer);
    timer = setTimeout(async () => {
      const needle = q.trim().toUpperCase();
      hits = needle ? await api.searchGenes(needle, 10) : [];
      active = 0;
      open = hits.length > 0;
      // An exactly typed symbol counts without picking it from the list.
      if (hits[0]?.symbol === needle) setValue(needle);
    }, 90);
  }

  function pick(h: GeneHit) {
    setValue(h.symbol);
    query = h.symbol;
    open = false;
  }

  function onkeydown(e: KeyboardEvent) {
    if (!open) return;
    if (e.key === "ArrowDown") {
      active = (active + 1) % hits.length;
      e.preventDefault();
    } else if (e.key === "ArrowUp") {
      active = (active - 1 + hits.length) % hits.length;
      e.preventDefault();
    } else if (e.key === "Enter") {
      pick(hits[active]);
      e.preventDefault();
    } else if (e.key === "Escape") {
      open = false;
    }
  }
</script>

<div class="relative">
  <input
    {id}
    class="field gene uppercase placeholder:normal-case placeholder:not-italic"
    {placeholder}
    autocomplete="off"
    spellcheck="false"
    role="combobox"
    aria-expanded={open}
    aria-controls={listId}
    aria-autocomplete="list"
    bind:value={query}
    oninput={() => {
      setValue("");
      search(query);
    }}
    onfocus={() => query && search(query)}
    onblur={() => setTimeout(() => (open = false), 120)}
    {onkeydown}
  />
  {#if open}
    <ul
      id={listId}
      role="listbox"
      class="absolute top-full right-0 left-0 z-30 mt-1 max-h-80 overflow-y-auto rounded-xl bg-raised p-1 shadow-[var(--shadow-pop)]"
    >
      {#each hits as h, i}
        <li role="option" aria-selected={i === active}>
          <button
            class="flex w-full flex-col items-start rounded-lg px-3 py-1.5 text-left {i === active ? 'bg-sunken' : ''}"
            onmousedown={(e) => {
              e.preventDefault();
              pick(h);
            }}
            onmouseenter={() => (active = i)}
          >
            <span class="flex w-full items-baseline justify-between gap-3">
              <span class="gene text-[14px] font-medium">{h.symbol}</span>
              <span class="num text-[11.5px] text-ink-3">{h.n_edges} interactions</span>
            </span>
            {#if h.preview}
              <span class="w-full truncate text-[12px] text-ink-3">with <span class="gene">{h.preview}</span></span>
            {/if}
          </button>
        </li>
      {/each}
    </ul>
  {/if}
</div>
