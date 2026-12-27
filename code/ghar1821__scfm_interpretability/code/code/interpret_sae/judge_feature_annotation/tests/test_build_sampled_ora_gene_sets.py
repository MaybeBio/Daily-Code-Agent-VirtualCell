"""Tests for build_sampled_ora_gene_sets: which ORA-annotated features are sampled."""

import pandas as pd

from interpret_sae.judge_feature_annotation.build_sampled_ora_gene_sets import draw_ora_features, sampled_ora_features
from interpret_sae.judge_feature_annotation.ora import NO_ENRICHMENT, NOT_ENOUGH_GENES


def _write_ora_annotations(tmp_path):
    """Features 0-3 have a GO term and 2-4 a KEGG term; 5 has neither, and 6 had
    too few genes for ORA."""
    go_terms = {0: "a", 1: "b", 2: "c", 3: "d", 4: NO_ENRICHMENT, 5: NO_ENRICHMENT, 6: NOT_ENOUGH_GENES}
    kegg_terms = {0: NO_ENRICHMENT, 1: NO_ENRICHMENT, 2: "e", 3: "f", 4: "g", 5: NO_ENRICHMENT, 6: NOT_ENOUGH_GENES}
    ora_annotations = pd.DataFrame(
        [{"feature": f, "method": "ora_go", "annotation": term} for f, term in go_terms.items()]
        + [{"feature": f, "method": "ora_kegg", "annotation": term} for f, term in kegg_terms.items()]
    )
    ora_annotations.to_csv(tmp_path / "ora_annotations.csv", index=False)


def test_sample_is_drawn_from_ora_annotated_features_only(tmp_path):
    _write_ora_annotations(tmp_path)

    two_each = sampled_ora_features(tmp_path / "ora_annotations.csv", n_sampled=2)
    more_than_there_are = sampled_ora_features(tmp_path / "ora_annotations.csv", n_sampled=10)

    assert set(two_each) <= {0, 1, 2, 3, 4}
    assert 2 <= len(two_each) <= 4
    assert two_each == sampled_ora_features(tmp_path / "ora_annotations.csv", n_sampled=2)
    # Asking for more than a method annotated takes all of them.
    assert more_than_there_are == [0, 1, 2, 3, 4]


def test_drawn_for_keeps_only_that_methods_features(tmp_path):
    _write_ora_annotations(tmp_path)

    go_only = sampled_ora_features(tmp_path / "ora_annotations.csv", n_sampled=2, drawn_for="ora_go")
    full_sample = sampled_ora_features(tmp_path / "ora_annotations.csv", n_sampled=2)

    # The same GO features as in the full sample's draw, and no others.
    assert go_only == sorted(draw_ora_features(tmp_path / "ora_annotations.csv", n_sampled=2)["ora_go"])
    assert len(go_only) == 2
    assert set(go_only) <= set(full_sample)
