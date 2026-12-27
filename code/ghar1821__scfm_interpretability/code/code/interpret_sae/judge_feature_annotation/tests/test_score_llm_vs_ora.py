"""Tests for score_llm_vs_ora, end to end with the real SapBERT model on small libraries."""

import json

import pandas as pd
import pytest

from interpret_sae.judge_feature_annotation.ora import GENE_SETS, NO_ENRICHMENT
from interpret_sae.judge_feature_annotation.run_llm_annotations import REFUSED
from interpret_sae.judge_feature_annotation.score_llm_vs_ora import score_llm_vs_ora

GO_TERMS = [
    "DNA Repair (GO:0006281)",
    "Heme Biosynthetic Process (GO:0006783)",
    "Glycolytic Process (GO:0006096)",
    "Cytoplasmic Translation (GO:0002181)",
]
KEGG_TERMS = ["Oxidative phosphorylation", "Ribosome", "Cell cycle"]


def _write_inputs(tmp_path, ora_rows, llm_rows):
    library_dir = tmp_path / "libraries"
    library_dir.mkdir()
    for method, terms in [("ora_go", GO_TERMS), ("ora_kegg", KEGG_TERMS)]:
        (library_dir / f"{GENE_SETS[method]}.json").write_text(json.dumps({term: ["A", "B"] for term in terms}))
    pd.DataFrame(ora_rows, columns=["feature", "method", "annotation"]).to_csv(tmp_path / "ora.csv", index=False)
    pd.DataFrame(llm_rows, columns=["feature", "annotation"]).to_csv(tmp_path / "llm.csv", index=False)
    return library_dir


def _score(tmp_path, library_dir):
    return score_llm_vs_ora(
        llm_annotations_path=tmp_path / "llm.csv",
        ora_annotations_path=tmp_path / "ora.csv",
        n_sampled=10,
        library_dir=library_dir,
        device="cpu",
    )


def test_each_ora_term_is_scored_against_the_rest_of_its_library(tmp_path):
    # Feature 0 has a GO and a KEGG term; feature 1 only a GO term; feature 2 refused.
    ora_rows = [
        (0, "ora_go", "DNA Repair (GO:0006281)"),
        (0, "ora_kegg", "Cell cycle"),
        (1, "ora_go", "Glycolytic Process (GO:0006096)"),
        (1, "ora_kegg", NO_ENRICHMENT),
        (2, "ora_go", "Heme Biosynthetic Process (GO:0006783)"),
        (2, "ora_kegg", NO_ENRICHMENT),
    ]
    llm_rows = [(0, "DNA repair"), (1, "Glucose breakdown to pyruvate"), (2, REFUSED)]
    library_dir = _write_inputs(tmp_path, ora_rows, llm_rows)

    scores = _score(tmp_path, library_dir)

    assert list(zip(scores["feature"], scores["ora_method"])) == [(0, "ora_go"), (0, "ora_kegg"), (1, "ora_go")]
    assert scores["drawn_for"].tolist() == ["ora_go;ora_kegg", "ora_go;ora_kegg", "ora_go"]
    # GO IDs are stripped, and the background is the rest of the term's library.
    assert scores["ora_term"].tolist() == ["DNA Repair", "Cell cycle", "Glycolytic Process"]
    assert scores["n_background"].tolist() == [len(GO_TERMS) - 1, len(KEGG_TERMS) - 1, len(GO_TERMS) - 1]
    # An LLM annotation identical to its GO term ranks first among the library's 4 terms.
    assert scores.loc[0, "percentile"] == pytest.approx(100 * (1 - 1 / len(GO_TERMS)))
    # The random term is never the ORA term itself.
    assert (scores["random_term"] != scores["ora_term"]).all()


def test_an_ora_term_missing_from_the_library_raises(tmp_path):
    library_dir = _write_inputs(tmp_path, [(0, "ora_go", "Not A Real Term (GO:9999999)")], [(0, "Something")])

    with pytest.raises(KeyError):
        _score(tmp_path, library_dir)


def test_without_n_sampled_every_annotated_feature_is_scored_with_no_drawn_for(tmp_path):
    # Feature 0 has a GO and a KEGG term, so two rows, each against its own library;
    # feature 1 has no term, so none.
    ora_rows = [
        (0, "ora_go", "DNA Repair (GO:0006281)"),
        (0, "ora_kegg", "Cell cycle"),
        (1, "ora_go", NO_ENRICHMENT),
        (1, "ora_kegg", NO_ENRICHMENT),
    ]
    library_dir = _write_inputs(tmp_path, ora_rows, [(0, "DNA repair"), (1, "Something")])

    scores = score_llm_vs_ora(
        llm_annotations_path=tmp_path / "llm.csv",
        ora_annotations_path=tmp_path / "ora.csv",
        library_dir=library_dir,
        device="cpu",
    )

    assert list(zip(scores["feature"], scores["ora_method"])) == [(0, "ora_go"), (0, "ora_kegg")]
    assert scores["n_background"].tolist() == [len(GO_TERMS) - 1, len(KEGG_TERMS) - 1]
    assert "drawn_for" not in scores.columns


def test_an_llm_feature_missing_from_the_ora_annotations_raises(tmp_path):
    library_dir = _write_inputs(
        tmp_path, [(0, "ora_go", "DNA Repair (GO:0006281)")], [(0, "DNA repair"), (5, "Ribosome biogenesis")]
    )

    with pytest.raises(ValueError, match="are not in"):
        score_llm_vs_ora(
            llm_annotations_path=tmp_path / "llm.csv",
            ora_annotations_path=tmp_path / "ora.csv",
            library_dir=library_dir,
            device="cpu",
        )


def test_an_llm_feature_outside_the_draw_raises(tmp_path):
    # Feature 5 is in the ORA annotations but has no term, so it can't have been drawn.
    library_dir = _write_inputs(
        tmp_path,
        [(0, "ora_go", "DNA Repair (GO:0006281)"), (5, "ora_go", NO_ENRICHMENT)],
        [(0, "DNA repair"), (5, "Ribosome biogenesis")],
    )

    with pytest.raises(ValueError, match="were not drawn"):
        _score(tmp_path, library_dir)
