<script lang="ts">
  import { save } from "@tauri-apps/plugin-dialog";
  import { goto } from "$app/navigation";
  import { page } from "$app/state";
  import { api, on, errText, type ScreenDetail } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import { fmtDuration, fmtInt, fmtLfc, fmtWhen } from "$lib/format";
  import Heatmap from "$lib/components/Heatmap.svelte";
  import Icon from "$lib/components/Icon.svelte";
  import ProgressBar from "$lib/components/ProgressBar.svelte";

  const id = $derived(Number(page.params.id));
  let d = $state<ScreenDetail | null>(null);
  let menu = $state(false);
  let view = $state<"ranking" | "heatmap">("ranking");

  async function load() {
    try {
      d = await api.getScreen(id);
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  $effect(() => {
    const sid = id;
    load();
    let t: ReturnType<typeof setTimeout>;
    const refresh = (p: { screen_id: number | null }) => {
      if (p.screen_id !== sid) return;
      clearTimeout(t);
      t = setTimeout(load, 300);
    };
    const a = on("run-finished", refresh);
    const b = on("run-started", refresh);
    return () => {
      a();
      b();
    };
  });

  const info = $derived(d?.info);
  const finished = $derived(!!info && info.done + info.failed + info.cancelled === info.total);
  const eta = $derived.by(() => {
    if (!info || !info.avg_duration_ms || finished || info.status !== "active") return null;
    const remaining = info.queued + info.running;
    const slots = Math.max(1, app.engine.slots || app.settings?.parallel_slots || 1);
    return (remaining / slots) * info.avg_duration_ms;
  });

  const scored = $derived(d ? d.rows.filter((r) => r.target_lfc != null) : []);
  // Floor of 0.25 LFC so mean-shift-only values (≈0) never look like real responses.
  const lollMax = $derived(Math.max(0.25, ...scored.map((r) => Math.abs(r.target_lfc!))));

  async function setStatus(s: "active" | "paused" | "cancelled") {
    await api.setScreenStatus(id, s);
    await load();
  }

  async function exportAs(kind: "long" | "summary") {
    menu = false;
    if (!info) return;
    const base = info.name.replace(/[^\w.+-]+/g, "_").slice(0, 60);
    const path = await save({
      defaultPath: `${base}_${kind}.csv`,
      filters: [{ name: "CSV", extensions: ["csv"] }],
    });
    if (!path) return;
    try {
      await api.exportScreen(id, path, kind);
      app.toast(`Exported to ${path}`, "ok");
    } catch (e) {
      app.toast(errText(e), "error");
    }
  }

  async function remove() {
    if (!confirm("Delete this screen and all of its runs?")) return;
    await api.deleteScreen(id);
    goto("/screens");
  }

  const callText = (dir: number | null, rank: number | null) =>
    dir == null ? "not listed" : `${dir > 0 ? "induced" : "repressed"}, rank ${Math.round(rank ?? 0) + 1}`;
  import PageHeader from "$lib/components/PageHeader.svelte";
  import StatusIcon from "$lib/components/StatusIcon.svelte";
</script>

<PageHeader crumbs={[{ label: "Screens", href: "/screens" }, { label: info?.name ?? "Screen" }]}>
  {#snippet actions()}
    {#if info}
      {#if !finished && info.status === "active"}
        <button class="btn btn-quiet btn-sm" onclick={() => setStatus("paused")}><Icon name="pause" size={12} /> Pause</button>
      {:else if !finished && info.status === "paused"}
        <button class="btn btn-quiet btn-sm" onclick={() => setStatus("active")}><Icon name="play" size={11} /> Resume</button>
      {/if}
      {#if !finished && info.status !== "cancelled"}
        <button class="btn btn-ghost btn-sm" onclick={() => setStatus("cancelled")}>Cancel remaining</button>
      {/if}
      <div class="relative">
        <button class="btn btn-quiet btn-sm" disabled={!info.done} onclick={() => (menu = !menu)} aria-expanded={menu}>
          <Icon name="download" size={13} /> Export
        </button>
        {#if menu}
          <div class="absolute right-0 z-30 mt-1 w-60 rounded-lg border border-line-strong bg-raised p-1 shadow-[var(--shadow-pop)]">
            <button class="w-full rounded-md px-2.5 py-1.5 text-left text-[12.5px] hover:bg-hover" onclick={() => exportAs("summary")}>One row per perturbation</button>
            <button class="w-full rounded-md px-2.5 py-1.5 text-left text-[12.5px] hover:bg-hover" onclick={() => exportAs("long")}>Every gene call, long format</button>
          </div>
        {/if}
      </div>
      <button class="btn btn-ghost btn-sm btn-icon" aria-label="Delete screen" onclick={remove}><Icon name="trash" size={14} /></button>
    {/if}
  {/snippet}
</PageHeader>

<div class="min-h-0 flex-1 overflow-y-auto">
  {#if d && info}
    <div class="mx-auto max-w-[1180px] px-10 pt-7 pb-16">
      <div class="mb-2 flex items-center gap-2 text-[12.5px] text-ink-2">
        <StatusIcon status={info.status === "paused" ? "paused" : info.status === "cancelled" ? "cancelled" : finished ? "done" : "running"} progress={info.total ? info.done / info.total : 0} />
        <span>{app.datasetTitle(info.dataset)}</span>
        <span class="text-ink-3">in</span>
        <span>{info.control_label}</span>
        <span class="text-ink-3">started {fmtWhen(info.created_at)}</span>
      </div>
      <h1 class="title-serif text-[32px]">{info.name}</h1>

      <section class="mt-6 overflow-hidden rounded-[10px] border border-line">
        <dl class="grid grid-cols-5">
          {#each [["Done", `${fmtInt(info.done)} of ${fmtInt(info.total)}`], ["Running", String(info.running)], ["Failed or cancelled", String(info.failed + info.cancelled)], ["Average per perturbation", fmtDuration(info.avg_duration_ms)], ["Time left", info.status === "paused" ? "Paused" : finished ? "Finished" : eta != null ? fmtDuration(eta) : "Estimating"]] as [k, v], i}
            <div class="px-4 py-3 {i ? 'border-l border-line' : ''}">
              <dt class="text-[11.5px] text-ink-3">{k}</dt>
              <dd class="mt-0.5 text-[18px] font-semibold tracking-[-0.01em]">{v}</dd>
            </div>
          {/each}
        </dl>
        <div class="border-t border-line px-4 py-3">
          <ProgressBar total={info.total} done={info.done} running={info.running} failed={info.failed + info.cancelled} />
          <div class="mt-2 flex gap-4 text-[11.5px] text-ink-3">
            <span class="flex items-center gap-1.5"><span class="dot bg-accent"></span>Done</span>
            <span class="flex items-center gap-1.5"><span class="dot bg-ink-3"></span>Running</span>
            <span class="flex items-center gap-1.5"><span class="dot bg-danger/70"></span>Failed or cancelled</span>
            <span class="flex items-center gap-1.5"><span class="dot bg-sunken ring-1 ring-line-strong"></span>Waiting</span>
          </div>
        </div>
      </section>

      <div class="mt-8 mb-3 flex items-center justify-between">
        <h2 class="text-[13px] font-semibold">
          {#if view === "heatmap"}
            Genes CellGemma ranks most often
          {:else if info.target_gene}
            Ranked by predicted <span class="gene">{info.target_gene}</span> response
          {:else}
            Perturbations
          {/if}
        </h2>
        <div class="seg" role="group" aria-label="View">
          <button aria-pressed={view === "ranking"} onclick={() => (view = "ranking")}>List</button>
          <button aria-pressed={view === "heatmap"} onclick={() => (view = "heatmap")} disabled={!d.heatmap.genes.length}>Heatmap</button>
        </div>
      </div>

      {#if view === "ranking"}
        <div class="overflow-hidden rounded-[10px] border border-line">
          <div class="grid h-9 grid-cols-[36px_18px_minmax(0,1fr)_240px_84px_168px_100px] items-center gap-3 border-b border-line px-3 text-[12px] text-ink-3">
            <span class="text-right">#</span>
            <span></span>
            <span>Perturbation</span>
            <span>{info.target_gene ? "Predicted LFC" : ""}</span>
            <span class="text-right">{info.target_gene ? "Value" : ""}</span>
            <span>{info.target_gene ? "CellGemma call" : ""}</span>
            <span class="text-right">Up / down</span>
          </div>
          <ul>
            {#each d.rows as r, i (r.run_id)}
              {@const p = app.progress[r.run_id]}
              <li>
                <a
                  href="/runs/{r.run_id}"
                  class="grid h-10 grid-cols-[36px_18px_minmax(0,1fr)_240px_84px_168px_100px] items-center gap-3 border-b border-line px-3 text-[13px] last:border-b-0 hover:bg-hover"
                >
                  <span class="num text-right text-[12px] text-ink-3">{i + 1}</span>
                  <StatusIcon status={r.status} progress={p ? p.tokens / p.max_tokens : null} />
                  <span class="truncate">{r.label}</span>
                  <span class="relative h-4" aria-hidden="true">
                    {#if r.target_lfc != null}
                      {@const x = 50 + (r.target_lfc / lollMax) * 46}
                      {@const tone = r.target_direction == null ? "bg-ink-3" : r.target_lfc >= 0 ? "bg-up" : "bg-down"}
                      <span class="absolute top-1/2 left-1/2 h-3 w-px -translate-y-1/2 bg-line-strong"></span>
                      <span class="absolute top-1/2 h-[2px] -translate-y-1/2 {tone}" style="left:{Math.min(50, x)}%; width:{Math.abs(x - 50)}%"></span>
                      <span class="absolute top-1/2 size-2.5 -translate-x-1/2 -translate-y-1/2 rounded-full ring-2 ring-[var(--c-surface)] {tone}" style="left:{x}%"></span>
                    {/if}
                  </span>
                  <span class="num text-right">{info.target_gene ? fmtLfc(r.target_lfc, 3) : ""}</span>
                  <span class="text-[12px] text-ink-2">{info.target_gene && r.status === "done" ? callText(r.target_direction, r.target_rank) : ""}</span>
                  <span class="num text-right text-[12px] text-ink-2">{r.n_up != null ? `${fmtInt(r.n_up)} / ${fmtInt(r.n_down)}` : "–"}</span>
                </a>
              </li>
            {/each}
          </ul>
        </div>
        {#if info.target_gene}
          <p class="mt-3 max-w-[80ch] text-[12px] text-ink-3">
            Fold changes are relative to the control cell and include the dataset-wide mean shift. Grey points mark
            perturbations where CellGemma did not list the gene, so the value is the mean shift alone. Treat the ranking as
            a shortlist for laboratory validation.
          </p>
        {/if}
      {:else}
        <div class="rounded-[10px] border border-line p-4">
          <Heatmap
            rows={d.heatmap.run_ids.map((rid) => ({ id: rid, label: d!.rows.find((r) => r.run_id === rid)?.label ?? `Run ${rid}` }))}
            genes={d.heatmap.genes}
            values={d.heatmap.values}
            onselect={(rid) => goto(`/runs/${rid}`)}
          />
        </div>
        <p class="mt-2.5 max-w-[80ch] text-[12px] text-ink-3">
          Genes CellGemma ranks highly most often across this screen, weighted by their fold change. Up to 60 finished perturbations are shown.
        </p>
      {/if}
    </div>
  {/if}
</div>
