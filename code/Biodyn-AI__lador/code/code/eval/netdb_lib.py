"""Loaders for curated causal networks (SIGNOR, OmniPath) as SIGNED directed graphs.

Every loader returns {source_symbol: {target_symbol: sign}} where sign is +1 (source activates
target), -1 (source inhibits target) or 0 (edge is known but its sign is not).

WHY SIGN MATTERS HERE. Knocking a gene down is a directional intervention. If g activates h, removing
g should LOWER h; if g represses h, removing h's repressor should RAISE it. Sign is the one thing a
curated database has that no expression-derived method has, so it is scored separately from mere
membership rather than folded into it.
"""
import csv, sys
from collections import defaultdict

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

# SIGNOR EFFECT strings -> sign. "form complex"/"unknown" carry no direction of effect.
_SIGNOR_UP = ("up-regulates",)
_SIGNOR_DOWN = ("down-regulates",)


def load_signor(path, protein_only=True, direct_only=False, min_score=0.0):
    """SIGNOR getHumanData.php TSV. protein_only drops phenotype/complex/chemical nodes, which are
    not measurable genes and cannot appear in an expression matrix."""
    g = defaultdict(dict)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b = (r.get("ENTITYA") or "").strip(), (r.get("ENTITYB") or "").strip()
            if not a or not b or a == b:
                continue
            if protein_only and (r.get("TYPEA") != "protein" or r.get("TYPEB") != "protein"):
                continue
            if direct_only and (r.get("DIRECT") or "").lower() not in ("t", "true", "yes"):
                continue
            try:
                if float(r.get("SCORE") or 0) < min_score:
                    continue
            except ValueError:
                pass
            eff = (r.get("EFFECT") or "").lower()
            s = 1 if eff.startswith(_SIGNOR_UP) else (-1 if eff.startswith(_SIGNOR_DOWN) else 0)
            # keep the stronger claim if the same pair appears twice with and without a sign
            if b not in g[a] or (g[a][b] == 0 and s != 0):
                g[a][b] = s
    return dict(g)


def load_omnipath(path, level_filter=None, source_filter=None, directed_only=True,
                  min_curation=0, types=None):
    """OmniPath interactions TSV (genesymbols=yes). Uses the CONSENSUS sign columns, which resolve
    resources that disagree, rather than the raw is_stimulation/is_inhibition."""
    g = defaultdict(dict)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b = r.get("source_genesymbol"), r.get("target_genesymbol")
            if not a or not b or a == b:
                continue
            if directed_only and (r.get("is_directed") or "").lower() not in ("true", "1"):
                continue
            if types and (r.get("type") not in types):
                continue
            if level_filter and level_filter not in (r.get("dorothea_level") or "").split(";"):
                continue
            if source_filter and source_filter not in (r.get("sources") or ""):
                continue
            try:
                if int(r.get("curation_effort") or 0) < min_curation:
                    continue
            except ValueError:
                pass
            up = (r.get("consensus_stimulation") or "").lower() in ("true", "1")
            dn = (r.get("consensus_inhibition") or "").lower() in ("true", "1")
            s = 1 if (up and not dn) else (-1 if (dn and not up) else 0)
            if b not in g[a] or (g[a][b] == 0 and s != 0):
                g[a][b] = s
    return dict(g)


def merge(*graphs):
    """Union of several signed graphs. A signed edge beats an unsigned one; a genuine sign CONFLICT
    between two sources is recorded as 0, not silently resolved by load order."""
    out = defaultdict(dict)
    for gr in graphs:
        for a, tg in gr.items():
            for b, s in tg.items():
                if b not in out[a]:
                    out[a][b] = s
                elif out[a][b] != s:
                    out[a][b] = s if out[a][b] == 0 else (out[a][b] if s == 0 else 0)
    return dict(out)


def stats(g, name="", measured=None):
    ne = sum(len(v) for v in g.values())
    ns = sum(1 for v in g.values() for s in v.values() if s != 0)
    line = f"{name:<34}{len(g):>7,} sources{ne:>11,} edges{100*ns/max(1,ne):>7.1f}% signed"
    if measured is not None:
        m = set(measured)
        cov = sum(1 for a in g for b in g[a] if b in m)
        line += f"{cov:>11,} edges into measured genes"
    return line
