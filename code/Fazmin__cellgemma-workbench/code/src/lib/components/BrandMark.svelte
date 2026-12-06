<script lang="ts">
  // Curly braces around three cells: a cell made of code. Braces use the ink colour,
  // cells the secondary ink, so the mark follows the light and dark themes.
  let { size = 20 }: { size?: number } = $props();

  // Thin lines fade at title-bar size, so small marks get a heavier stroke.
  const stroke = $derived(size <= 24 ? 4.5 : 3.5);
</script>

<svg width={size} height={size} viewBox="0 0 64 64" aria-hidden="true" class="shrink-0">
  <path
    d="M38.21 41.7C37.65 43.81 34.38 46.16 31.97 46.84C29.55 47.52 25.29 47.35 23.71 45.79C22.12 44.23 21.77 39.87 22.47 37.48C23.16 35.1 25.71 32.03 27.85 31.48C29.99 30.94 33.58 32.49 35.3 34.2C37.03 35.9 38.77 39.59 38.21 41.7Z"
    fill="var(--c-ink-2)"
  />
  <path
    d="M42.25 28.49C41.24 29.71 38.32 30.31 36.53 30.01C34.73 29.72 32.05 28.22 31.49 26.69C30.92 25.16 31.96 22.19 33.13 20.84C34.31 19.49 36.97 18.29 38.54 18.59C40.12 18.89 41.96 21 42.57 22.65C43.19 24.3 43.26 27.26 42.25 28.49Z"
    fill="var(--c-ink-2)"
  />
  <path
    d="M26.94 24.95C25.92 25.32 24.02 24.7 23.06 23.91C22.1 23.13 20.98 21.33 21.17 20.24C21.35 19.14 23 17.73 24.17 17.34C25.33 16.94 27.31 17.14 28.14 17.86C28.97 18.58 29.34 20.46 29.14 21.64C28.94 22.82 27.95 24.57 26.94 24.95Z"
    fill="var(--c-ink-2)"
  />
  <path
    d="M23 10C18.5 10 16 12.5 16 17V26C16 29.5 13.5 32 10 32C13.5 32 16 34.5 16 38V47C16 51.5 18.5 54 23 54M41 10C45.5 10 48 12.5 48 17V26C48 29.5 50.5 32 54 32C50.5 32 48 34.5 48 38V47C48 51.5 45.5 54 41 54"
    fill="none"
    stroke="var(--c-ink)"
    stroke-width={stroke}
    stroke-linecap="round"
    stroke-linejoin="round"
  />
</svg>
