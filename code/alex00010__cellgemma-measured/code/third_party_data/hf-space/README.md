# The hosted demo's inference code

`engine.py` from Google's own CellGemma Space, **Apache 2.0**, sha256 (16) `3bc6cb059d7aacdd`:

    curl -sL -o engine.py \
      https://huggingface.co/spaces/google/cellgemma/raw/main/engine.py

Kept because it does **two things that appear in no documentation**: it deduplicates emitted genes
by their first appearance, and it applies a floor of 550 to the up-regulated count when a run is
truncated. Neither `is_truncated`, nor the deduplication, nor the 550 is mentioned in the model card
or in `inference.md`. That is the whole point of `IDEA-abstention.md`: documented and deployed do
not agree, and the deployed one is what the demo actually serves.

Read as a text file for comparison. **It is not imported and not run.**
