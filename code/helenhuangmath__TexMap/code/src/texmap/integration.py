"""Integration engine: selectable methods and query modes.

One engine is implemented today: ``texmap_axis``, the dependency-free kNN projection in
Tex-axis space. It is the default. scVI, scANVI, scGPT, Harmony and Seurat are registered as
PLANNED backends so that the interface is stable, but none of them is implemented: asking for
one runs ``texmap_axis`` and the result says so (``method_requested`` / ``method_used`` /
``note``). ``method_used`` always names the engine that actually ran.

Methods:  texmap_axis (default, implemented) | scVI | scANVI | scGPT zero-shot |
          scGPT fine-tune | Harmony | Seurat   (planned)
Modes:    integrate_all | project_query | label_transfer | nearest_tex_states | compare_conditions
"""
from __future__ import annotations

import importlib.util
from typing import Dict, List, Optional

from texmap.io import Matrix
from texmap.projection import ReferenceAtlas, normalize, project
from texmap.tex_axes import axis_names, score_tex_axes

# `requires` is the library a real backend would need; `implemented` says whether TexMap has
# that backend. Only the axis engine does.
METHODS = [
    {"key": "texmap_axis", "label": "TexMap axis projection", "requires": None,
     "implemented": True, "default": True},
    {"key": "scVI", "label": "scVI", "requires": "scvi", "implemented": False},
    {"key": "scANVI", "label": "scANVI (label-aware)", "requires": "scvi", "implemented": False},
    {"key": "scgpt_zeroshot", "label": "scGPT zero-shot", "requires": "scgpt", "implemented": False},
    {"key": "scgpt_finetune", "label": "scGPT fine-tune", "requires": "scgpt", "implemented": False},
    {"key": "harmony", "label": "Harmony", "requires": "harmonypy", "implemented": False},
    {"key": "seurat", "label": "Seurat (R)", "requires": "rpy2", "implemented": False},
]
DEFAULT_METHOD = "texmap_axis"
ENGINE = "texmap-axis-projection"

QUERY_MODES = [
    {"key": "project_query", "label": "Project new query to TexAtlas", "default": True},
    {"key": "integrate_all", "label": "Integrate all datasets"},
    {"key": "label_transfer", "label": "Label transfer"},
    {"key": "nearest_tex_states", "label": "Find nearest Tex states"},
    {"key": "compare_conditions", "label": "Compare conditions"},
]
DEFAULT_MODE = "project_query"


def _available(requires: Optional[str]) -> bool:
    """Whether the library a backend would need can be imported (not whether it is implemented)."""
    if requires is None:
        return True
    return importlib.util.find_spec(requires) is not None


def methods_payload() -> dict:
    methods = [{**m, "available": bool(m["implemented"]), "library_installed": _available(m["requires"])}
               for m in METHODS]
    return {
        "methods": methods,
        "modes": QUERY_MODES,
        "default_method": DEFAULT_METHOD,
        "default_mode": DEFAULT_MODE,
    }


def _resolve_method(method: str) -> dict:
    """Describe what will run for a requested method. Unknown names are an error."""
    for m in METHODS:
        if m["key"] == method:
            if m["implemented"]:
                return {"method_requested": m["key"], "method_used": "texmap_axis", "engine": ENGINE,
                        "implemented": True, "note": "TexMap axis-space projection."}
            return {"method_requested": m["key"], "method_used": "texmap_axis", "engine": ENGINE,
                    "implemented": False, "requested": m["key"],
                    "note": f"{m['label']} is not implemented yet; ran TexMap axis-space projection instead."}
    known = ", ".join(m["key"] for m in METHODS)
    raise ValueError(f"Unknown integration method '{method}'. Known methods: {known}.")


def run(mode: str, method: str, counts: Matrix, atlas: ReferenceAtlas,
        pathway_sets=None, k: int = 8) -> dict:
    mode = mode or DEFAULT_MODE
    if mode not in {m["key"] for m in QUERY_MODES}:
        known = ", ".join(m["key"] for m in QUERY_MODES)
        raise ValueError(f"Unknown query mode '{mode}'. Known modes: {known}.")
    meta = _resolve_method(method or DEFAULT_METHOD)
    proj = project(counts, atlas, pathway_sets, source="query", k=k)
    result = {"mode": mode, **meta, **proj}
    if not meta["implemented"]:
        result["warnings"] = [meta["note"], *proj.get("warnings", [])]

    if mode == "integrate_all":
        result["integrated"] = _integrate_all(proj, atlas)
    elif mode == "label_transfer":
        result["label_transfer"] = [{"cell": c["cell"], "predicted_label": c["predicted_label"],
                                     "confidence": c["projection_confidence"]} for c in proj["cells"]]
    elif mode == "nearest_tex_states":
        result["nearest"] = _nearest_states(proj, atlas)
    elif mode == "compare_conditions":
        result["comparison"] = _compare_to_atlas(proj, atlas)
    # project_query: the base projection is the answer
    return result


def _integrate_all(proj: dict, atlas: ReferenceAtlas) -> dict:
    names = axis_names()
    ref = [{"cell": c, "source": "reference", "UMAP1": atlas.coords[c][0], "UMAP2": atlas.coords[c][1],
            "label": atlas.labels.get(c)} for c in atlas.cells]
    return {"n_reference": len(ref), "n_query": proj["n_cells"],
            "n_total": len(ref) + proj["n_cells"], "axes": names}


def _nearest_states(proj: dict, atlas: ReferenceAtlas, top: int = 3) -> List[dict]:
    out = []
    for c in proj["cells"]:
        neigh = c.get("_neighbours", [])[:top]
        states = [atlas.labels.get(n, "?") for n in neigh]
        out.append({"cell": c["cell"], "nearest_states": states,
                    "predicted_label": c["predicted_label"]})
    return out


def _compare_to_atlas(proj: dict, atlas: ReferenceAtlas) -> dict:
    """Compare the query cohort's mean axes vs the reference atlas (condition = query vs atlas)."""
    names = axis_names()
    q_mean = {a: round(sum(c[a] for c in proj["cells"]) / max(1, proj["n_cells"]), 3) for a in names}
    r_mean = {a: round(sum(atlas.axes.get(c, {}).get(a, 0.0) for c in atlas.cells) / max(1, len(atlas.cells)), 3)
              for a in names}
    delta = {a: round(q_mean[a] - r_mean[a], 3) for a in names}
    return {"query_mean_axes": q_mean, "atlas_mean_axes": r_mean, "delta": delta}
