<script lang="ts">
  import type { PertSpec, PertKind } from "$lib/api";
  import GeneSearch from "./GeneSearch.svelte";
  import SmilesView from "./SmilesView.svelte";
  import PerturbationEditor from "./PerturbationEditor.svelte";
  import Icon from "./Icon.svelte";
  import { blank } from "$lib/pert";

  let { spec = $bindable(), nested = false }: { spec: PertSpec; nested?: boolean } = $props();

  const KINDS: { kind: PertKind; label: string }[] = [
    { kind: "drug", label: "Drug" },
    { kind: "knockdown", label: "Knockdown" },
    { kind: "cytokine", label: "Cytokine" },
    { kind: "clinical", label: "Clinical" },
    { kind: "combo", label: "Combination" },
    { kind: "custom", label: "Custom" },
  ];
  const kinds = $derived(nested ? KINDS.filter((k) => k.kind !== "combo" && k.kind !== "custom") : KINDS);

  const uid = Math.random().toString(36).slice(2, 7);
</script>

<div class="space-y-4">
  <div class="seg grid w-full {nested ? 'grid-cols-4' : 'grid-cols-3'}" role="group" aria-label="Perturbation type">
    {#each kinds as k}
      <button aria-pressed={spec.kind === k.kind} onclick={() => spec.kind !== k.kind && (spec = blank(k.kind))}>
        {k.label}
      </button>
    {/each}
  </div>

  {#if spec.kind === "drug"}
    <div>
      <label class="label" for="dn-{uid}">Drug name</label>
      <input id="dn-{uid}" class="field" placeholder="e.g. Panobinostat" bind:value={spec.name} />
    </div>
    <div>
      <label class="label" for="ds-{uid}">SMILES</label>
      <textarea
        id="ds-{uid}"
        class="field font-mono text-[12px] break-all"
        rows="2"
        spellcheck="false"
        placeholder="Canonical SMILES of the compound"
        bind:value={spec.smiles}
      ></textarea>
    </div>
    {#if !nested}
      <SmilesView smiles={spec.smiles} />
    {/if}
    <div class="flex gap-2">
      <div class="flex-1">
        <label class="label" for="dc-{uid}">Concentration</label>
        <input id="dc-{uid}" class="field num" inputmode="decimal" bind:value={spec.concentration} />
      </div>
      <div class="w-28">
        <label class="label" for="du-{uid}">Unit</label>
        <select id="du-{uid}" class="field" bind:value={spec.unit}>
          <option>nM</option>
          <option>uM</option>
          <option>mM</option>
        </select>
      </div>
    </div>
  {:else if spec.kind === "knockdown" || spec.kind === "cytokine"}
    <div>
      <label class="label" for="g-{uid}">{spec.kind === "knockdown" ? "Gene to knock down" : "Cytokine gene"}</label>
      <GeneSearch id="g-{uid}" bind:value={spec.gene} placeholder={spec.kind === "cytokine" ? "e.g. IFNG" : "e.g. MYC"} />
      <p class="mt-1.5 text-[12px] text-ink-3">
        {#if spec.kind === "knockdown"}
          Described to the model by the gene's knowledge-graph neighbourhood, as the model card specifies.
        {:else}
          Written as the gene name with its knowledge-graph sentence. The model card gives no label for
          cytokines; check the prompt preview.
        {/if}
      </p>
    </div>
  {:else if spec.kind === "clinical"}
    <div>
      <label class="label" for="cl-{uid}">Treatment</label>
      <input id="cl-{uid}" class="field" placeholder="e.g. anti-PD-1" bind:value={spec.name} />
      <p class="mt-1.5 text-[12px] text-ink-3">Plain-text treatment name, as used for the TISCH2 cohorts.</p>
    </div>
  {:else if spec.kind === "combo"}
    <div class="space-y-3">
      {#each spec.items as _, i}
        <div class="rounded-xl border border-line bg-raised p-3">
          <div class="mb-2 flex items-center justify-between">
            <span class="text-[12.5px] font-medium text-ink-2">Perturbation {i + 1}</span>
            {#if spec.items.length > 1}
              <button
                class="btn btn-ghost btn-sm"
                aria-label="Remove perturbation {i + 1}"
                onclick={() => spec.kind === "combo" && spec.items.splice(i, 1)}
              >
                <Icon name="x" size={14} />
              </button>
            {/if}
          </div>
          <PerturbationEditor bind:spec={spec.items[i]} nested />
        </div>
      {/each}
      {#if spec.items.length < 4}
        <button class="btn btn-quiet btn-sm" onclick={() => spec.kind === "combo" && spec.items.push({ kind: "knockdown", gene: "" })}>
          <Icon name="plus" size={14} /> Add perturbation
        </button>
      {/if}
    </div>
  {:else if spec.kind === "custom"}
    <div>
      <label class="label" for="cu-{uid}">Name</label>
      <input id="cu-{uid}" class="field" placeholder="How this run is listed" bind:value={spec.label} />
    </div>
    <div>
      <label class="label" for="ct-{uid}">Perturbation text</label>
      <textarea
        id="ct-{uid}"
        class="field font-mono text-[12px]"
        rows="5"
        spellcheck="false"
        placeholder="Exact text placed between the preamble and Source:"
        bind:value={spec.text}
      ></textarea>
      <p class="mt-1.5 text-[12px] text-ink-3">
        Sent to the model verbatim. Formats the model was not trained on can degrade predictions.
      </p>
    </div>
  {/if}
</div>
