# The results

Two different things:

- **Model runs**, in folders: `identity/`, `k562_v2_112/`, `globin_gold_64/`, `chemistry_nolit/`…
  One JSON per run, with the generated text, the tokens, the model revision, the quantization and
  the temperature. This is the raw data: every analysis is redone from here without switching a GPU
  back on.
- **Analysis outputs**, as standalone JSON files named by date or by subject: what each script
  computed.

Warnings about the raw data, in case you reanalyse it:

- The `termino` ("finished") flag is **broken** in runs generated in batches. Reconstruct it with
  `tokens_generados < max_new_tokens`. Two analyses collapsed from trusting it.
- Alternating signs (`+ − + −`) are the model's **list format**, not a degenerate loop. The right
  filter is `distinct genes / genes named ≥ 0.5`.
- The unit of analysis is the **run**, not the gene: hundreds of genes coming out of thirty runs
  are not hundreds of independent observations.
