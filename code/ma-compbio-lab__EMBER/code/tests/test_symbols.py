"""Symbol matching used by extract_embeddings.py (--hgnc-table / --symbol-map)."""
import pandas as pd

from ember.symbols import load_hgnc, load_symbol_map, resolve_model_symbols

VOCAB = {"AARS1", "H2AZ1", "GAPDH", "ACTB", "NEW1", "NEW2"}


def _hgnc(tmp_path):
    rows = [
        # symbol, ensembl id, previous symbols, aliases, status
        ("AARS1", "ENSG01", "AARS", "", "Approved"),
        ("H2AZ1", "ENSG02", "H2AFZ|H2AZ", "", "Approved"),
        ("NEW1", "ENSG03", "SHARED", "", "Approved"),     # SHARED is a previous symbol of two genes
        ("NEW2", "ENSG04", "SHARED", "ALI", "Approved"),
        ("ACTB", "ENSG05", "OLDACTB", "", "Approved"),
        ("GAPDH", "ENSG06", "WITHDRAWN_PREV", "", "Entry Withdrawn"),
    ]
    path = tmp_path / "hgnc.txt"
    pd.DataFrame(rows, columns=["symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol", "status"]
                 ).to_csv(path, sep="\t", index=False)
    return load_hgnc(path)


def test_hgnc_rules(tmp_path):
    hgnc = _hgnc(tmp_path)
    names = ["GAPDH", "AARS", "H2AFZ", "SHARED", "ALI", "OLDACTB", "ACTB", "NOVEL"]
    ens = ["ENSG06", "ENSG01.3", "zzz", "zzz", "zzz", "zzz", "ENSG05", "zzz"]
    out, rules = resolve_model_symbols(names, VOCAB, ensembl_ids=ens, hgnc=hgnc)
    assert list(out) == ["GAPDH", "AARS1", "H2AZ1", "SHARED", "NEW2", "OLDACTB", "ACTB", "NOVEL"]
    assert list(rules) == ["", "ensembl", "prev", "unmapped", "alias",
                           "refused_prev_present", "", "unmapped"]


def test_symbol_map_and_duplicates(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("dataset_symbol\tvocab_symbol\nAARS\tAARS1\nAARS_dup\tAARS1\nX\tNOT_IN_VOCAB\n")
    out, rules = resolve_model_symbols(["AARS", "AARS_dup", "X"], VOCAB, symbol_map=load_symbol_map(path))
    assert list(out) == ["AARS1", "AARS_dup", "X"]
    assert list(rules) == ["map", "refused_map_duplicate", "unmapped"]
