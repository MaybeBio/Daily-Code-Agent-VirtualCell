"""Match dataset gene symbols to the model vocabulary.

The model vocabulary uses current HGNC symbols (AARS1, H2AZ1, ...). Datasets
annotated with an older release name some of those genes differently (AARS,
H2AFZ, ...), and a plain name lookup would drop them as out of vocabulary.
`resolve_model_symbols` finds, for each gene that is not in the vocabulary, the
vocabulary symbol it corresponds to. Sources are tried in this order:

  1. map     : an explicit ``dataset_symbol -> vocab_symbol`` table
  2. ensembl : the gene's Ensembl id -> HGNC approved symbol
  3. prev    : the name is a previous symbol of exactly one HGNC gene
  4. alias   : the name is an alias of exactly one HGNC gene

A match is used only if the vocabulary symbol is not already the name of
another gene in the same dataset and no other gene has claimed it, so no gene
is ever fed to the model twice.

The HGNC table is the public ``hgnc_complete_set.txt`` download
(https://www.genenames.org/download/archive/).
"""
from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd


def _unique_lookup(hgnc, col):
    """Symbol listed in `col` ('|'-separated) -> approved symbol, when it names ONE gene."""
    s = hgnc[["symbol", col]].dropna()
    s = s.assign(k=s[col].str.split("|")).explode("k")
    s["k"] = s["k"].str.strip()
    n = s.groupby("k")["symbol"].nunique()
    s = s[s["k"].isin(n[n == 1].index)]
    return s.drop_duplicates("k").set_index("k")["symbol"].to_dict()


def load_hgnc(path):
    """Read an HGNC complete-set table into lookup dicts {ensembl, prev, alias}."""
    h = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    need = {"symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol"}
    if not need <= set(h.columns):
        raise ValueError(f"{path}: not an HGNC complete-set table (missing {sorted(need - set(h.columns))})")
    if "status" in h.columns:
        h = h[h["status"] == "Approved"]
    ens = (h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id")
           .set_index("ensembl_gene_id")["symbol"].to_dict())
    return {"ensembl": ens, "prev": _unique_lookup(h, "prev_symbol"),
            "alias": _unique_lookup(h, "alias_symbol")}


def load_symbol_map(path):
    """Read a two-column table ``dataset_symbol, vocab_symbol`` (TSV or CSV, with header)."""
    df = pd.read_csv(path, sep=None, engine="python", dtype=str)
    if not {"dataset_symbol", "vocab_symbol"} <= set(df.columns):
        raise ValueError(f"{path}: expected columns 'dataset_symbol' and 'vocab_symbol'")
    df = df.dropna(subset=["dataset_symbol", "vocab_symbol"])
    return dict(zip(df["dataset_symbol"], df["vocab_symbol"]))


def resolve_model_symbols(names, vocab, *, ensembl_ids=None, hgnc=None, symbol_map=None):
    """Return the symbol each gene should enter the model under.

    Args:
        names:       dataset gene symbols, one per gene (the keys of the output pickle).
        vocab:       container of model vocabulary symbols.
        ensembl_ids: optional Ensembl gene ids aligned with `names` (version suffix ignored).
        hgnc:        optional dict from `load_hgnc`.
        symbol_map:  optional dict from `load_symbol_map`.
    Returns:
        (model_symbols, rules): two arrays aligned with `names`. `model_symbols[i]` is the
        vocabulary symbol for gene i (its own name when no match applies; such a gene is
        out of vocabulary if the name is not in `vocab`). `rules[i]` is one of '', 'map',
        'ensembl', 'prev', 'alias', 'unmapped', or 'refused_<rule>_present/duplicate'.
    """
    names = np.asarray(names, dtype=object)
    present = set(names)
    out = names.copy()
    rules = np.full(len(names), "", dtype=object)
    claimed = set()
    for i, g in enumerate(names):
        if g in vocab:
            continue
        candidates = []
        if symbol_map is not None:
            candidates.append(("map", symbol_map.get(g)))
        if hgnc is not None:
            if ensembl_ids is not None:
                candidates.append(("ensembl", hgnc["ensembl"].get(str(ensembl_ids[i]).split(".")[0])))
            candidates.append(("prev", hgnc["prev"].get(g)))
            candidates.append(("alias", hgnc["alias"].get(g)))
        new, rule = next(((c, r) for r, c in candidates if c is not None and c in vocab), (None, None))
        if new is None:
            rules[i] = "unmapped"
        elif new in present:
            rules[i] = f"refused_{rule}_present"
        elif new in claimed:
            rules[i] = f"refused_{rule}_duplicate"
        else:
            claimed.add(new)
            out[i], rules[i] = new, rule
    return out, rules


def summarize_rules(rules):
    """'173 ensembl, 1 prev' style summary of the genes that were renamed."""
    counts = Counter(r for r in rules if r in ("map", "ensembl", "prev", "alias"))
    return ", ".join(f"{n} {r}" for r, n in counts.items()) or "none"
