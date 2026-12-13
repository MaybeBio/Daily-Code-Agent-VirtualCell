"""Constants fixed before analysis. Changing anything here invalidates the preregistration."""

from __future__ import annotations

MODEL_ID = "google/cellgemma-e4b"

# Pin this. Results are scoped to one revision; "main" is not a revision.
# Hub commit fetched 2026-12-09; the model card read for prompts.py and decoder.py is from it.
MODEL_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"

# --- Preregistered analysis constants -------------------------------------------------
SEED = 20261208
N_FOLDS = 5
N_BOOTSTRAP = 10_000
ALPHA = 0.05

# Stage 1 samples per prompt. Generation is stochastic at temperature 0.7; one draw is not
# a prediction.
N_SAMPLES_PER_PROMPT = 5
TEMPERATURE = 0.7
MAX_NEW_TOKENS = 8192

# Minimum donors per condition for a cell type to be analysed at all.
MIN_DONORS_PER_CONDITION = 20

TOP_K_DEG = 50
CELL_SENTENCE_LENGTH = 1000  # top-N expressed genes that represent a cell

# --- Decoders shipped with the model --------------------------------------------------
# Directory names under decoders/ at MODEL_REVISION. The card's prose groups Nadig/Replogle as
# one dataset, but it ships as four per-cell-line decoders.
SHIPPED_DECODERS = {
    "small_molecule": ("tahoe", "l1000", "emeraldbay", "sciplex"),
    "crispr": ("hepg2", "jurkat", "k562", "rpe1", "vcc", "norman"),
    "cytokine_clinical": ("parse", "dong", "tisch"),
}
ALL_DECODERS = tuple(d for group in SHIPPED_DECODERS.values() for d in group)

# controls_sample.json ships example control cells (verified by Gate 0 stage_prompt).
DECODERS_WITH_CONTROL_CELLS = ("k562", "tahoe")

# Western reference decoders for this study (both are CellGemma fine-tuning datasets).
# `dong` is 10x Chromium (platform-matched to Burkina Faso); `parse` is Parse Evercode
# (exploratory only per PREREGISTRATION.md Section 8 confound rule).
PRIMARY_WESTERN_DECODER = "dong"
WESTERN_REFERENCE_DECODERS = ("dong", "parse")

# --- Verified public cohorts ----------------------------------------------------------
COHORTS = {
    "burkina_faso_malaria": {
        "role": "primary_african",
        "accessions": ("GSE273781", "GSE273785"),
        "zenodo_doi": "10.5281/zenodo.14719257",
        "pmcid": "PMC11947175",
        "platform": "10x_chromium_3prime",
        "n_donors": 126,
    },
    "onek1k_western": {
        "role": "primary_western_baseline",
        "cellxgene_collection": "dde06e0f-ab3b-46be-96a2-a8082383c4a1",
        "platform": "10x_chromium_3prime",
        "n_donors": 982,
    },
    "dong_pbmc": {
        "role": "primary_western_decoder",
        "dryad_doi": "10.5061/dryad.4xgxd25g1",
        "decoder": "dong",
        "platform": "10x_chromium",
        "n_donors": 3,
    },
    "parse_10m": {
        "role": "exploratory_western_decoder",
        "figshare_doi": "10.6084/m9.figshare.28589774",
        "hf_dataset": "slaf-project/Parse-10M",
        "decoder": "parse",
        "platform": "parse_evercode",
        "n_donors": 12,
        "exclusion_reason": "platform confound (Parse Evercode vs 10x Chromium)",
    },
    "ethiopia_hiv_leishmania": {
        "role": "exploratory_african",
        "cellxgene_collection": "126afc71-47fb-4e9d-8aaf-9d9f61e0ac77",
        "platform": "10x_chromium_5prime",
        "n_donors": 2,
        "exclusion_reason": "below MIN_DONORS_PER_CONDITION (2 donors/group < 20)",
    },
    "fresh_acute_hiv": {
        "role": "exploratory_african",
        "platform": "seq_well",
        "n_donors": 4,
        "exclusion_reason": "platform confound (Seq-Well vs 10x) and below MIN_DONORS_PER_CONDITION",
    },
}
