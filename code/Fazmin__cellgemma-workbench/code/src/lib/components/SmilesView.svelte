<script lang="ts">
  import { onMount } from "svelte";
  import { app } from "$lib/app.svelte";

  let { smiles, height = 150 }: { smiles: string; height?: number } = $props();

  let svg: SVGSVGElement;
  let state = $state<"empty" | "ok" | "error">("empty");
  let Drawer: any = null;

  onMount(async () => {
    const mod: any = await import("smiles-drawer");
    Drawer = mod.default ?? mod;
    draw(smiles);
  });

  $effect(() => {
    app.resolvedTheme; // redraw with the right ink when the theme changes
    draw(smiles);
  });

  function draw(s: string) {
    if (!Drawer || !svg) return;
    const text = s.trim();
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    if (!text) {
      state = "empty";
      return;
    }
    const dark = app.resolvedTheme === "dark";
    // Our own element palettes so bonds always use the app's ink (heteroatoms keep
    // conventional CPK-like hues, toned for each surface).
    const ink = dark ? "#e4e9ec" : "#1b2228";
    const theme = (o: string, n: string, s: string) => ({
      FOREGROUND: ink, BACKGROUND: "transparent",
      C: ink, O: o, N: n, F: "#2f9e5b", CL: "#2f9e5b", BR: "#b5642a", I: "#7d4fb0",
      P: "#b5642a", S: s, B: "#b5642a", SI: "#b5642a", H: dark ? "#9aa6ae" : "#56626c",
    });
    try {
      const drawer = new Drawer.SvgDrawer({
        width: svg.clientWidth || 320,
        height,
        bondThickness: 1.2,
        fontSizeLarge: 9,
        fontSizeSmall: 6,
        padding: 12,
        compactDrawing: false,
        themes: {
          perturbaLight: theme("#d0453b", "#2f6fd6", "#b8960f"),
          perturbaDark: theme("#f07a6e", "#7aa6f5", "#d9b640"),
        },
      });
      Drawer.parse(
        text,
        (tree: unknown) => {
          drawer.draw(tree, svg, dark ? "perturbaDark" : "perturbaLight");
          // smiles-drawer pads to a square viewBox; fit the molecule's real bounds instead.
          try {
            const b = svg.getBBox();
            const pad = Math.max(b.width, b.height) * 0.06 + 4;
            svg.setAttribute("viewBox", `${b.x - pad} ${b.y - pad} ${b.width + 2 * pad} ${b.height + 2 * pad}`);
            svg.removeAttribute("width");
            svg.removeAttribute("height");
            svg.style.width = "100%";
            svg.style.height = "100%";
          } catch {}
          state = "ok";
        },
        () => (state = "error"),
      );
    } catch {
      state = "error";
    }
  }
</script>

<div class="relative overflow-hidden rounded-lg border border-line bg-raised" style="height:{height}px">
  <svg bind:this={svg} class="h-full w-full" style="background:transparent" aria-label="Structure preview"></svg>
  {#if state !== "ok"}
    <div class="absolute inset-0 flex items-center justify-center text-[12px] text-ink-3">
      {state === "error" ? "Could not read this SMILES string" : "Structure preview appears here"}
    </div>
  {/if}
</div>
