<script lang="ts">
  import { save } from "@tauri-apps/plugin-dialog";
  import { page } from "$app/state";
  import { api, errText, type CompareResult } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import Scatter from "$lib/components/Scatter.svelte";
  import Icon from "$lib/components/Icon.svelte";
  import PageHeader from "$lib/components/PageHeader.svelte";

  const a = $derived(Number(page.url.searchParams.get("a")));
  const b = $derived(Number(page.url.searchParams.get("b")));
  let res = $state<CompareResult | null>(null);
  let error = $state("");

  $effect(() => {
    const [ra, rb] = [a, b];
    res = null;
    error = "";
    api.compareRuns(ra, rb).then((r) => (res = r)).catch((e) => (error = errText(e)));
  });

  const fmt = (v: number | null, d = 2) => (v == null ? "–" : v.toFixed(d));
  // Same perturbation twice (e.g. two seeds): tell the runs apart by number.
  const same = $derived(!!res && res.a.label === res.b.label);
  const la = $derived(res ? (same ? `${res.a.label}, run ${res.a.id}` : res.a.label) : "");
  const lb = $derived(res ? (same ? `${res.b.label}, run ${res.b.id}` : res.b.label) : "");

  function topList(dir: 1 | -1, which: "a" | "b", n = 15) {
    if (!res) return [];
    const key = which === "a" ? "rank_a" : "rank_b";
    const dk = which === "a" ? "dir_a" : "dir_b";
    return res.points
      .filter((p) => p[dk] === dir && p[key] != null)
      .sort((x, y) => (x[key] as number) - (y[key] as number))
      .slice(0, n);
  }
  const shared = (gene: string, dir: 1 | -1) => {
    const p = res?.points.find((q) => q.gene === gene);
    return !!p && p.dir_a === dir && p.dir_b === dir;
  };

  async function exportCsv() {
    const path = await save({ defaultPath: `compare_run${a}_run${b}.csv`, filters: [{ name: "CSV", extensions: ["csv"] }] });
    if (!path) return;
    try {
      await api.exportCompare(a, b, path);
      app.toast(`Exported to ${path}`, "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }
</script>

<PageHeader crumbs={[{ label: "History", href: "/history" }, { label: "Compare" }]}>
  {#snippet actions()}
    {#if res}
      <button class="btn btn-quiet btn-sm" onclick={exportCsv}><Icon name="download" size={13} /> Export CSV</button>
    {/if}
  {/snippet}
</PageHeader>

<div class="min-h-0 flex-1 overflow-y-auto">
  <div class="mx-auto max-w-[1180px] px-10 pt-7 pb-16">
    {#if error}
      <p class="text-[13px] text-danger">{error}</p>
    {:else if res}
      <header>
        <h1 class="title-serif text-[30px]">
          <a class="hover:underline" href="/runs/{res.a.id}">{la}</a>
          <span class="font-normal text-ink-3">and</span>
          <a class="hover:underline" href="/runs/{res.b.id}">{lb}</a>
        </h1>
        <p class="mt-1.5 text-[12.5px] text-ink-2">
          {app.datasetTitle(res.a.dataset)}, {res.a.control_label}
          {#if res.a.dataset !== res.b.dataset || res.a.control_id !== res.b.control_id}
            <span class="text-ink-3">compared with</span> {app.datasetTitle(res.b.dataset)}, {res.b.control_label}
          {/if}
        </p>
      </header>

      <dl class="mt-6 grid grid-cols-5 overflow-hidden rounded-[10px] border border-line">
        {#each [["Pearson r", fmt(res.pearson)], ["Spearman ρ", fmt(res.spearman)], ["Induced overlap", `${Math.round(res.jaccard_up * 100)}%`], ["Repressed overlap", `${Math.round(res.jaccard_down * 100)}%`], ["Shared in top 100", String(res.top100_overlap)]] as [k, v], i}
          <div class="px-4 py-3 {i ? 'border-l border-line' : ''}">
            <dt class="text-[11.5px] text-ink-3">{k}</dt>
            <dd class="mt-0.5 text-[18px] font-semibold tracking-[-0.01em]">{v}</dd>
          </div>
        {/each}
      </dl>
      <p class="mt-2 text-[12px] text-ink-3">Correlations over the {res.shared_genes.toLocaleString()} genes either run lists.</p>

      <section class="mt-6 rounded-[10px] border border-line p-4">
        <Scatter points={res.points} labelA={la} labelB={lb} />
      </section>

      <section class="mt-10 grid grid-cols-2 gap-8">
        {#each [1, -1] as const as dir}
          <div>
            <h2 class="mb-3 flex items-center gap-2 text-[14px] font-semibold">
              <span class="dot {dir > 0 ? 'bg-up' : 'bg-down'}"></span>
              Top {dir > 0 ? "induced" : "repressed"} genes
            </h2>
            <div class="grid grid-cols-2 gap-4 text-[13px]">
              {#each ["a", "b"] as const as w}
                <ol class="space-y-0.5">
                  <li class="mb-1 truncate text-[12px] text-ink-2">{w === "a" ? la : lb}</li>
                  {#each topList(dir, w) as p, i}
                    <li class="flex items-baseline gap-2">
                      <span class="num w-5 text-right text-[11.5px] text-ink-3">{i + 1}</span>
                      <span class="gene {shared(p.gene, dir) ? 'font-semibold' : 'text-ink-2'}">{p.gene}</span>
                    </li>
                  {/each}
                </ol>
              {/each}
            </div>
          </div>
        {/each}
      </section>
      <p class="mt-4 text-[12px] text-ink-3">Genes in bold are called in the same direction by both runs.</p>
    {/if}
  </div>
</div>
