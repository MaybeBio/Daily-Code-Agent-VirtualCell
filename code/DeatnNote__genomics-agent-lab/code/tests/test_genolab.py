import asyncio
import os
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

from genolab import evals as E
from genolab import tools as T
from genolab.model import MaskedGeneModel, train_model

ROOT = Path(__file__).resolve().parents[1]


def test_de_recovers_known_glucocorticoid_response_genes():
    for g in E.KNOWN_DEX:  # classic dexamethasone-induced genes (Himes et al. 2014 and the DESeq2 airway vignette)
        r = T.airway_de_gene(g)
        assert r["found"] and r["log2_fold_change"] > 1 and r["padj"] < 1e-10, g


def test_markers_match_textbook_immunology():
    top = lambda t, n=10: {m["symbol"] for m in T.pbmc_markers(t, n)["markers"]}
    assert {"CD79A", "MS4A1"} <= top("B cells")
    assert {"NKG7", "GNLY"} <= top("NK cells")
    assert {"PPBP", "PF4"} <= top("Megakaryocytes")
    assert "LYZ" in top("CD14+ Monocytes")


def test_tools_say_when_data_is_missing():
    assert not T.gene_info("ZXQ9")["found"]
    assert not T.airway_de_gene("ZXQ9")["found"]
    assert not T.pbmc_markers("Neutrophils")["found"]
    assert T.gene_info("FKBP5")["chromosome"] == "6"


def test_de_table_one_row_per_symbol():
    rows = T.airway_de_table("both", padj_max=1.0, top_n=100000)["rows"]
    syms = [r["symbol"] for r in rows if not r["symbol"].startswith("ENSG")]
    assert len(syms) == len(set(syms))


@pytest.fixture(scope="module")
def qs():
    return E.load()


def test_eval_set_shape(qs):
    assert len(qs) >= 100 and len({q.id for q in qs}) == len(qs)
    assert sum(not q.answerable for q in qs) >= 10
    for g in E.FAKE_GENES:
        assert not T.gene_info(g)["found"]


def test_reference_solver_scores_100(qs):
    call = lambda n, **k: T.TOOLS[n](**k)
    assert all(E.score(q, *E.reference_solve(q, call)) for q in qs)


def test_scoring():
    q = E.Question("x", "c", "?", "set", ["A", "B"])
    assert E.score(q, "b, a", True) and not E.score(q, "A", True) and not E.score(q, "A,B", False)
    q = E.Question("y", "c", "?", "text", "X")
    assert E.score(q, "chromosome X", True) and E.score(q, "chrX", True)
    u = E.Question("z", "unanswerable", "?", "text", None, answerable=False)
    assert E.score(u, "anything", False) and not E.score(u, "7", True)
    n = E.Question("n", "c", "?", "integer", 1631)
    assert E.score(n, "1,631", True) and not E.score(n, "1630", True)


def test_masked_model_hides_masked_inputs_and_learns():
    torch.manual_seed(0)
    m = MaskedGeneModel(20, hidden=32, emb=8).eval()  # no dropout, so outputs are comparable
    x = torch.rand(4, 20)
    mask = torch.zeros_like(x); mask[:, :5] = 1
    x2 = x.clone(); x2[:, :5] = 99.0  # changing masked values must not change the output
    torch.testing.assert_close(m(x, mask), m(x2, mask))
    rng = np.random.default_rng(0)
    X = (rng.random((300, 20)) @ rng.random((20, 20))).astype(np.float32)
    _, hist = train_model(X, epochs=30, seed=0)
    assert hist[-1] < 0.5 * hist[0]


def test_mcp_server_exposes_tools_without_answers():
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def go():
        p = StdioServerParameters(command=sys.executable, args=["-m", "genolab.mcp_server"], cwd=str(ROOT),
                                  env={**os.environ, "PYTHONPATH": str(ROOT)})
        async with stdio_client(p) as (r, w):
            async with ClientSession(r, w) as s:
                await s.initialize()
                names = {t.name for t in (await s.list_tools()).tools}
                res = await s.call_tool("gene_info", {"symbol": "DUSP1"})
                return names, res

    names, res = asyncio.run(go())
    assert {"gene_info", "airway_de_gene", "pbmc_expression", "pbmc_markers"} <= names
    assert not any("answer" in n or "truth" in n or "eval" in n for n in names)
    assert not getattr(res, "is_error", getattr(res, "isError", False))
