# Biomedical AI

**Curiosity is All You Need.** Code, notebooks, and companion notes for **Biomedical AI** — visual breakdowns of frontier AI × medicine & science breakthroughs (foundation models, preprints, open-source releases, and papers), with practical workflows you can run on your own machine.

- **YouTube:** [Biomedical AI](https://www.youtube.com/@biomedical_ai_pc)
- **Blog & write-ups:** [jonaswolber.dev](https://jonaswolber.dev)
- **Studio Engine:** [Paper Booth](https://github.com/Prgrmmrjns/paper-booth) (open-source Antigravity MCP App for Manim + Whisper video production)
- **Author:** Jonas Wolber

## Episodes

| # | Episode | Video | Folder | Highlights |
| :-: | :--- | :---: | :--- | :--- |
| **05** | **Claude Just Found a Possible 23rd Amino Acid (Claude Conjectures Explained)** | [Full (16:19)](https://youtu.be/nrBFilfVkcE) | [`episodes/claude-conjectures/`](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/episodes/claude-conjectures) | Anthropic Dec 2026 · 270 biological conjectures from 600B bases + 2.6T protein alignments (`VIA-align`), Model 4→7 10× jump, 23rd AA, 1-nt ciliate splicing, shark smell, 4 lab wins (Ebg, FRIDGE, corals, inteins), hummingbird & hippo medicine clues |
| **04** | **Yann LeCun's JEPA Explained: Why LLMs Can't Fix Medicine** | [Full (9:38)](https://youtu.be/MgtP8dwmtx0) | [`episodes/counterfactual-jepa/`](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/episodes/counterfactual-jepa) | Plain-English JEPA architecture (encoder, latent space, predictor, collapse) + Brain/ECG/CGM/Clin-JEPA, LLM-JEPA fusion & 3 clinical roadblocks |
| **03** | **Is Vibe-Publishing the Next Big Thing? Inside OpenScientist** | [Full (9:43)](https://youtu.be/AUxkvXwubpA) · [Short](https://youtube.com/shorts/P7xBwTjRgTw) | [`episodes/openscientist/`](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/episodes/openscientist) | *Nature Medicine* 2026 · Apache 2.0 AI co-scientist, 10-round loop, air-gapped local LLMs, blinded clinical trial & 4 quiet failure modes |
| **02** | **CellGemma: Running Google DeepMind's Virtual Cell Model Locally via Ollama** | [Full (18:41)](https://youtu.be/YO8RwS0iLxE) · [Short](https://youtube.com/shorts/HgQfeOJ4pxI) | [`episodes/cellgemma/`](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/episodes/cellgemma) | Token-preserving Q8_0 `Modelfile`, Stage 1 (Ollama) + Stage 2 (`ExpressionDecoder` MLP), 3 researcher workflows (drug screen, CRISPR KD, dose-response sweep) |
| **01** | **Can AI Learn Cancer Without Human Labels? (THREADS)** | [Full (7:22)](https://youtu.be/We5UsttvvXo) · [Short](https://youtube.com/shorts/sc_fzKMn5do) | [`episodes/threads/`](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/episodes/threads) | *Nature Cancer* 2026 · Multimodal pathology foundation model trained on 47,000+ slides paired with RNA & DNA |

## Built With Paper Booth

Every episode is scripted, animated in Manim, recorded slide-by-slide in the Antigravity side pane, and auto-synced with local Whisper + FFmpeg using **[Paper Booth](https://github.com/Prgrmmrjns/paper-booth)**.

## License

Code and notebooks in this repository are released under the [MIT License](https://github.com/Prgrmmrjns/paper_club/blob/HEAD/LICENSE). Underlying model weights (e.g., `google/cellgemma-e4b`, Apache 2.0) remain subject to their respective upstream licenses.
