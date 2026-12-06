<script lang="ts">
  import { getCurrentWindow } from "@tauri-apps/api/window";
  import Icon from "./Icon.svelte";

  const win = getCurrentWindow();
</script>

<div class="flex">
  <button class="flex w-11 items-center justify-center text-ink-2 hover:bg-sunken hover:text-ink" aria-label="Minimize" onclick={() => win.minimize()}>
    <Icon name="min" size={15} />
  </button>
  <button class="flex w-11 items-center justify-center text-ink-2 hover:bg-sunken hover:text-ink" aria-label="Maximize" onclick={() => win.toggleMaximize()}>
    <Icon name="max" size={13} />
  </button>
  <button class="flex w-11 items-center justify-center text-ink-2 hover:bg-[#c42b1c] hover:text-white" aria-label="Close" onclick={() => win.close()}>
    <Icon name="close" size={15} />
  </button>
</div>
