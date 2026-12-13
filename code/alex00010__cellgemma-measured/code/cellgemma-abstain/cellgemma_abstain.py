"""Tell apart CellGemma's dataset prior from its perturbation-specific signal, per gene.

WHY THIS EXISTS
---------------
CellGemma returns one number per gene, which is the sum of two very different things:

  A = ``mean_delta_global``, the decoder's fixed dataset prior. It does not depend on your
      experiment: it is a constant of the released checkpoint.
  B = the perturbation-specific delta for the compound or knockout you actually asked about.

When a gene is absent from the Stage-1 ``+GENE`` / ``-GENE`` token stream, ``ExpressionDecoder``
substitutes that gene's ``mean_delta_global`` silently. So B is exactly 0 and the returned value
is the prior alone, with nothing in the output to say so.

How often that happens was measured independently, over 5,430 runs, by
``nminusonee/cellgemma-diagnostics`` (failure mode 1, "Calibration, Ranking Collapse &
mean_delta_global Fallback"): ``CD274`` collapses to its exact prior in 94.71% of runs and
``GPNMB`` in 98.45%. That measurement is theirs, not ours.

What is missing, and what this does, is to surface it **at prediction time**: given a saved
generation, say for each gene you care about whether the answer contains any information about
your perturbation at all.

WHAT IT REPORTS
---------------
For each requested gene:

  named        whether the gene appeared in the Stage-1 list, in how many replicates, and at
               what average position
  A            its ``mean_delta_global``
  signs        the emitted direction in each replicate where it was named
  verdict      ``specific``  - named in every replicate; B != 0
               ``PRIOR ONLY`` - named in none; B == 0 by construction, so the prediction is the
                              prior and carries nothing about your perturbation
               ``UNSTABLE``   - named in some replicates and not others

The ``PRIOR ONLY`` verdict is exact, not estimated: it follows from how the decoder fills absent
genes, so it needs no training, no calibration and no GPU.

DECLARED LIMITS
---------------
1. This reads **saved generations**. It does not run the model, so it reports *whether* B is zero,
   and cannot report the *value* of B when the gene is named - that needs the decoder plus the
   cell's baseline expression.
2. The abstention rate depends on how long the Stage-1 list is, and list length varies a lot
   between runs and prompts. Longer lists name more genes and abstain less. Any comparison of
   abstention rates across conditions has to be made at matched list length. ``--stats`` prints
   the list lengths so this stays visible.
3. A ``specific`` verdict says the gene was named, not that the named value is correct.
4. Some generations degenerate into an exact alternating ``+GENE -GENE +GENE ...`` loop and run
   to the token cap. In that mode almost every gene gets "named", so verdicts computed from such
   a run read ``specific`` for genes the model never really committed to. The loop trap and its
   trap was identified by ``nminusonee/cellgemma-diagnostics`` section 3.1 (``272/360`` runs
   ending in exact ``1024/1024`` alternating loops). Raising ``repetition_penalty`` above 1.0
   makes it worse, but it is **not** caused by it: their own table reports ``50/80`` (62.5%)
   loops at ``rp = 1.00``, and the 12 loops seen here came from runs with no repetition penalty
   at all. So there is no sampling setting to turn it off; the run has to be discarded. This tool
   measures each run's sign-alternation fraction and **drops degenerate runs by default**; pass
   ``--include-degenerate`` to keep them.
5. The reported position is of the gene's **first** occurrence, and the two official
   implementations disagree about that. The model card's reference ``reconstruct()`` keeps every
   occurrence, feeds its index within the up/down list as the ``rank`` feature, and writes
   results with ``residual_vec[idxs] = deltas``, so a repeated gene's **last** occurrence wins.
   Google's own hosted demo instead keeps the **first** valid occurrence of each symbol
   (``if sym in g2i and sym not in seen``). This tool follows the hosted demo. The demo also
   applies an undocumented mitigation the guide does not mention: when the generation was
   truncated it floors the effective list lengths at 550
   (``eff_up = max(len(up), 550) if is_truncated``), which changes the ``rank``/``len`` features
   the decoder sees. So for a truncated run, "named" does not by itself tell you what the
   decoder was fed.

USAGE
-----
    python cellgemma_abstain.py RUNS.json --decoder-dir path/to/decoders/tahoe
    python cellgemma_abstain.py RUNS.json --decoder-dir ... --genes ATXN2,SOD1,APP
    python cellgemma_abstain.py RUNS.json --decoder-dir ... --top-prior 20 --stats

RUNS.json is a list of records (or an object with a "corridas"/"runs" list), each carrying the
raw Stage-1 text under "salida", "output" or "text".
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

TOKEN = re.compile(r"([+-])([A-Za-z0-9._-]+)")
TEXT_KEYS = ("salida", "output", "text", "generation")
LIST_KEYS = ("corridas", "runs", "generations")

SPECIFIC, PRIOR_ONLY, UNSTABLE = "specific", "PRIOR ONLY", "UNSTABLE"

# A run whose signs alternate at or above this fraction is treated as the degenerate
# +GENE -GENE loop of limit 4, not as a prediction. Measured on 30 saved generations the
# statistic is bimodal: 18 runs fell in 49.2-86.9% and 12 in 99.9-100%, with nothing in
# between, so the exact cut-off inside that gap does not matter.
DEGENERATE_ALTERNATION = 0.95
MIN_TOKENS_TO_JUDGE = 10


def alternation(text: str) -> float:
    """Fraction of adjacent signs that differ, over the RAW token stream.

    It must be the raw stream, not ``stage1_list``: the loop repeats genes, so after
    de-duplication a perfectly alternating run measures only 76-89% and the loop hides.
    ~0.5 is what an unstructured list gives; 1.0 is the exact +/-/+/- loop.
    Returns 0.0 for streams too short to judge.
    """
    signs = [sign for sign, _gene in TOKEN.findall(text or "")]
    if len(signs) <= MIN_TOKENS_TO_JUDGE:
        return 0.0
    changes = sum(1 for a, b in zip(signs, signs[1:]) if a != b)
    return changes / (len(signs) - 1)


def duplicate_fraction(text: str) -> float:
    """Share of emitted tokens that repeat a gene already emitted in the same run."""
    tokens = TOKEN.findall(text or "")
    if not tokens:
        return 0.0
    return 1.0 - len({gene for _sign, gene in tokens}) / len(tokens)


def is_degenerate(text: str) -> bool:
    """True if this run is in the alternating loop and must not be used for verdicts."""
    return alternation(text) >= DEGENERATE_ALTERNATION


def split_runs(runs: list) -> tuple:
    """Partition runs into (usable, degenerate), by the alternation test."""
    usable, degenerate = [], []
    for r in runs:
        (degenerate if is_degenerate(run_text(r)) else usable).append(r)
    return usable, degenerate


def stage1_list(text: str) -> list[tuple[str, str]]:
    """Genes in the order the model emitted them, de-duplicated, as (gene, '+'|'-')."""
    seen: set[str] = set()
    out: list[tuple[str, str]] = []
    for sign, gene in TOKEN.findall(text or ""):
        if gene not in seen:
            seen.add(gene)
            out.append((gene, sign))
    return out


def load_prior(decoder_dir: str) -> dict[str, float]:
    path = os.path.join(decoder_dir, "mean_delta_global.json")
    if not os.path.isfile(path):
        sys.exit("no mean_delta_global.json in %s" % decoder_dir)
    with open(path, encoding="utf-8") as fh:
        return {k: float(v) for k, v in json.load(fh).items()}


def run_text(record) -> str:
    if isinstance(record, str):
        return record
    for k in TEXT_KEYS:
        if isinstance(record, dict) and isinstance(record.get(k), str):
            return record[k]
    return ""


def load_runs(path: str) -> list:
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    if isinstance(data, dict):
        for k in LIST_KEYS:
            if isinstance(data.get(k), list):
                return data[k]
        return [data]
    return data


def verdict_for(named: int, total: int) -> str:
    if total and named == total:
        return SPECIFIC
    if named == 0:
        return PRIOR_ONLY
    return UNSTABLE


def analyse(runs: list, prior: dict, genes: list[str]) -> list[dict]:
    lists = [stage1_list(run_text(r)) for r in runs]
    rows = []
    for gene in genes:
        positions, signs = [], []
        for lst in lists:
            for i, (g, s) in enumerate(lst):
                if g == gene:
                    positions.append(i + 1)
                    signs.append(s)
                    break
        named, total = len(positions), len(lists)
        rows.append(
            {
                "gene": gene,
                "prior": prior.get(gene),
                "named": named,
                "runs": total,
                "fraction": named / total if total else 0.0,
                "mean_position": sum(positions) / named if named else None,
                "signs": "".join(signs),
                "verdict": verdict_for(named, total),
            }
        )
    return rows


DEFAULT_GENES = ["ATXN2", "ATXN1", "SOD1", "TARDBP", "HTT", "SNCA", "APP", "GRN"]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Separate CellGemma's dataset prior from its perturbation-specific signal.")
    ap.add_argument("runs", help="JSON file of saved generations")
    ap.add_argument("--decoder-dir", required=True, help="directory holding mean_delta_global.json")
    ap.add_argument("--genes", default="", help="comma-separated gene symbols")
    ap.add_argument("--top-prior", type=int, default=0, help="instead of --genes, the N genes with the largest |prior|")
    ap.add_argument("--stats", action="store_true", help="also print Stage-1 list lengths (see limit 2)")
    ap.add_argument("--include-degenerate", action="store_true",
                    help="keep runs stuck in the alternating +GENE -GENE loop (see limit 4); off by default")
    args = ap.parse_args(argv)

    all_runs = load_runs(args.runs)
    prior = load_prior(args.decoder_dir)

    usable, degenerate = split_runs(all_runs)
    runs = all_runs if args.include_degenerate else usable
    if degenerate and not args.include_degenerate:
        alts = [alternation(run_text(r)) for r in degenerate]
        dups = [duplicate_fraction(run_text(r)) for r in degenerate]
        print("DROPPED %d of %d runs stuck in the alternating +GENE -GENE loop (limit 4):"
              % (len(degenerate), len(all_runs)))
        print("  sign alternation %.1f-%.1f%% of adjacent tokens, %.0f-%.0f%% of tokens repeat a gene."
              % (100 * min(alts), 100 * max(alts), 100 * min(dups), 100 * max(dups)))
        print("Those runs name almost every gene, so verdicts from them would read 'specific'")
        print("for genes the model never committed to. Use --include-degenerate to keep them.")
        print()
    if not runs:
        print("NO USABLE RUNS: all %d runs are in the alternating loop." % len(all_runs))
        print("No verdict can be given from this file. Note that the loop is NOT cured by setting")
        print("repetition_penalty = 1.0: the diagnostics report sees it in 50/80 runs at rp = 1.00.")
        print("Re-run with --include-degenerate only if you know what you are looking at.")
        return 2

    if args.genes:
        genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    elif args.top_prior:
        genes = [g for g, _ in sorted(prior.items(), key=lambda kv: -abs(kv[1]))][: args.top_prior]
    else:
        genes = DEFAULT_GENES

    rows = analyse(runs, prior, genes)

    print("runs: %d   genes queried: %d   prior entries: %d" % (len(runs), len(genes), len(prior)))
    if args.stats:
        lengths = sorted(len(stage1_list(run_text(r))) for r in runs)
        print("Stage-1 list lengths: min %d  median %d  max %d" % (lengths[0], lengths[len(lengths) // 2], lengths[-1]))
        print("(abstention rates are only comparable at matched list length)")
    print()
    print("%-12s %12s %10s %9s %8s  %s" % ("gene", "A (prior)", "named", "position", "signs", "verdict"))
    print("-" * 78)
    for r in rows:
        print(
            "%-12s %12s %6d/%-3d %9s %8s  %s"
            % (
                r["gene"],
                ("%+.6f" % r["prior"]) if r["prior"] is not None else "not in prior",
                r["named"],
                r["runs"],
                ("%.0f" % r["mean_position"]) if r["mean_position"] else "-",
                r["signs"] or "-",
                r["verdict"],
            )
        )

    abstain = [r["gene"] for r in rows if r["verdict"] == PRIOR_ONLY]
    print()
    print("ABSTAIN on %d of %d genes: %s" % (len(abstain), len(rows), ", ".join(abstain) or "(none)"))
    if abstain:
        print("For those, CellGemma's output is exactly mean_delta_global:")
        print("it carries no information about the perturbation you asked about.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
