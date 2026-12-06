<script lang="ts">
  import { page } from "$app/state";
  import { api } from "$lib/api";
  import RunView from "$lib/components/RunView.svelte";
  import PageHeader from "$lib/components/PageHeader.svelte";

  const id = $derived(Number(page.params.id));
  let label = $state("Run");
  $effect(() => {
    api.getRun(id).then((r) => (label = r.summary.label)).catch(() => {});
  });
</script>

<PageHeader crumbs={[{ label: "History", href: "/history" }, { label }]} />
<div class="min-h-0 flex-1 overflow-y-auto">
  {#key id}
    <RunView runId={id} />
  {/key}
</div>
