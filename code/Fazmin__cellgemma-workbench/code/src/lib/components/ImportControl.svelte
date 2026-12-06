<script lang="ts">
  import { open } from "@tauri-apps/plugin-dialog";
  import { api, errText } from "$lib/api";
  import { app } from "$lib/app.svelte";
  import Icon from "./Icon.svelte";

  let { dataset, onclose }: { dataset: string; onclose: (id: number | null) => void } = $props();

  let path = $state("");
  let label = $state("");
  let normalized = $state(false);
  let busy = $state(false);
  let error = $state("");

  async function pick() {
    const f = await open({ title: "Expression profile", filters: [{ name: "CSV or TSV", extensions: ["csv", "tsv", "txt"] }] });
    if (typeof f === "string") {
      path = f;
      if (!label) label = f.split(/[\\/]/).pop()?.replace(/\.[^.]+$/, "") ?? "";
    }
  }

  async function submit() {
    busy = true;
    error = "";
    try {
      const r = await api.importControl(dataset, path, label, normalized);
      app.toast(`Imported ${r.matched_genes.toLocaleString()} genes, ${r.expressed_genes.toLocaleString()} expressed`, "ok");
      onclose(r.id);
    } catch (e) {
      error = errText(e);
    } finally {
      busy = false;
    }
  }
</script>

<div class="fixed inset-0 z-40 flex items-center justify-center bg-black/25" role="presentation" onclick={() => onclose(null)}>
  <div
    class="w-[520px] rounded-2xl bg-surface p-6 shadow-[var(--shadow-pop)]"
    role="dialog"
    aria-modal="true"
    aria-labelledby="imp-title"
    tabindex="-1"
    onclick={(e) => e.stopPropagation()}
    onkeydown={(e) => e.key === "Escape" && onclose(null)}
  >
    <h2 id="imp-title" class="text-[16px] font-semibold">Import a control profile</h2>
    <p class="mt-1.5 text-[13px] text-ink-2">
      A two-column CSV or TSV: HGNC gene symbol, then value. Use pseudobulked raw counts; the app keeps the
      dataset's genes, normalises library size to the dataset's scale and applies log1p, as the model card specifies.
    </p>

    <div class="mt-5 space-y-4">
      <div>
        <div class="label">File</div>
        <div class="flex gap-2">
          <div class="field flex items-center truncate text-[13px] {path ? '' : 'text-ink-3'}">{path || "No file chosen"}</div>
          <button class="btn btn-quiet" onclick={pick}><Icon name="folder" size={15} /> Choose</button>
        </div>
      </div>
      <div>
        <label class="label" for="imp-label">Name</label>
        <input id="imp-label" class="field" bind:value={label} placeholder="e.g. Thyroid line 8505C, untreated" />
      </div>
      <label class="flex items-start gap-2.5 text-[13px]">
        <input type="checkbox" class="mt-0.5 size-4 accent-[var(--c-btn)]" bind:checked={normalized} />
        <span>
          Values are already library-size normalised and log1p-transformed
          <span class="block text-[12px] text-ink-3">Leave unchecked for raw counts.</span>
        </span>
      </label>
      {#if error}<p class="text-[13px] text-danger">{error}</p>{/if}
    </div>

    <div class="mt-6 flex justify-end gap-2">
      <button class="btn btn-ghost" onclick={() => onclose(null)}>Cancel</button>
      <button class="btn btn-primary" disabled={!path || busy} onclick={submit}>{busy ? "Importing…" : "Import profile"}</button>
    </div>
  </div>
</div>
