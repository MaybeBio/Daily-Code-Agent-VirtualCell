"""
Are there fully-perturbed pathway modules? (the one regime where MRA worked)

Stage 1 failed on the whole 1,835-gene subsystem, and its own self-test says
why the shape of the problem matters: at FULL coverage the estimator returns
the exact Jacobian even with 20% noise, while at 75% coverage it predicts
held-out perturbations at zero. The Replogle screen perturbs ~1,800 of 8,562
measured genes -- 21% coverage of the cell, which is the bad regime.

But coverage is a property of a chosen subsystem, not of the screen. A curated
pathway or complex whose members are ALL in the perturbed set is a fully
covered subsystem of 10-60 genes, which is exactly the regime that works.

This step measures how many such modules the curated pathway databases
actually give, on the genes this screen perturbs:

  Reactome        ReactomePathways.gmt (gene symbols, 2,868 pathways)
  KEGG            REST link/hsa + list/hsa (Entrez -> symbol)
  WikiPathways    current GMT (Entrez -> symbol)
  complexes       CORUM / hu.MAP via OmniPath, already used in Stage 1

It reports coverage, module counts by size, and how much each source adds
beyond the complexes that Stage 1 already had -- i.e. whether pathway
databases are worth adding at all, measured rather than assumed.

Run: python -m src.stage1p --line K562_essential
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw/pathways")
PROC = Path("data/proc")
REPORTS = Path("reports")
MIN_SIZE, MAX_SIZE = 4, 80          # a module smaller than 4 says nothing; larger is a catalogue
MIN_CELLS = 20


def subsystem(line: str) -> tuple[np.ndarray, np.ndarray]:
    """The genes Stage 1 uses: measured AND perturbed with enough cells."""
    z = np.load(PROC / f"{line}_stratified_targets_0b3.npz", allow_pickle=True)
    genes = z["var_symbols"].astype(str)
    perts = z["pert_names"].astype(str)
    n_cells = z["n_unstratified"]
    uniq, counts = np.unique(genes, return_counts=True)
    unambiguous = set(uniq[counts == 1])
    measured = set(genes)
    sub = np.array(sorted({p for p, n in zip(perts, n_cells)
                           if n >= MIN_CELLS and p in measured and p in unambiguous}))
    return sub, genes


def read_gmt_symbols(path: Path) -> dict[str, list[str]]:
    out = {}
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if len(f) > 2:
            out[f[0].split("%")[0]] = [g for g in f[2:] if g]
    return out


def read_gmt_entrez(path: Path, entrez2sym: dict[str, str]) -> dict[str, list[str]]:
    out = {}
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if len(f) > 2:
            syms = [entrez2sym[g] for g in f[2:] if g in entrez2sym]
            if syms:
                out[f[0].split("%")[0]] = syms
    return out


def kegg_entrez_map() -> dict[str, str]:
    m = {}
    for line in (RAW / "kegg_gene_names.tsv").read_text().splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        sym = f[3].split(";")[0].split(",")[0].strip()
        if sym and " " not in sym:
            m[f[0].split(":")[1]] = sym
    return m


def kegg_sets(entrez2sym: dict[str, str]) -> dict[str, list[str]]:
    names = {}
    for line in (RAW / "kegg_path_names.tsv").read_text().splitlines():
        f = line.split("\t")
        if len(f) >= 2:
            names[f[0].replace("path:", "")] = f[1]
    sets: dict[str, list[str]] = {}
    for line in (RAW / "kegg_path_gene.tsv").read_text().splitlines():
        f = line.split("\t")
        if len(f) < 2:
            continue
        p = f[0].replace("path:", "")
        g = entrez2sym.get(f[1].split(":")[1])
        if g:
            sets.setdefault(names.get(p, p), []).append(g)
    return sets


MSIGDB = {"MSigDB Hallmark": "h.all",
          "MSigDB C2:CGP (perturbation signatures)": "c2.cgp",
          "MSigDB C2:CP (canonical pathways)": "c2.cp",
          "MSigDB C3:TFT (TF targets)": "c3.tft",
          "MSigDB C5:GO-BP": "c5.go.bp",
          "MSigDB C5:GO-CC": "c5.go.cc",
          "MSigDB C6 (oncogenic)": "c6.all"}


def msigdb_sets() -> dict[str, dict[str, list[str]]]:
    """MSigDB collections, symbol GMTs, one dict per collection."""
    out = {}
    for label, stem in MSIGDB.items():
        f = RAW / "msigdb" / f"{stem}.gmt"
        if f.exists():
            out[label] = read_gmt_symbols(f)
    return out


def all_sources() -> dict[str, dict[str, list[str]]]:
    """Every curated collection in one place, so stage1p and stage1q agree."""
    e2s = kegg_entrez_map()
    src = {"Reactome": read_gmt_symbols(RAW / "ReactomePathways.gmt"),
           "KEGG": kegg_sets(e2s),
           "WikiPathways": read_gmt_entrez(RAW / "wikipathways.gmt", e2s),
           "complexes (CORUM/hu.MAP)": complex_sets()}
    src.update(msigdb_sets())
    return src


def complex_sets() -> dict[str, list[str]]:
    f = PROC / "network" / "complexes.parquet"
    if not f.exists():
        return {}
    d = pd.read_parquet(f)
    return {n: [g for g in str(c).split("_") if g]
            for n, c in zip(d.name.astype(str), d.components_genesymbols)}


def score_source(name: str, sets: dict[str, list[str]], sub: set, measured: set) -> tuple[dict, dict]:
    rows = {"source": name, "n_sets": len(sets)}
    covered_any, modules = set(), {}
    full, near, sizes = 0, 0, []
    genes_in_db = set()
    for sid, members in sets.items():
        members = sorted(set(members))
        genes_in_db.update(members)
        inside = [g for g in members if g in sub]
        if not members:
            continue
        frac = len(inside) / len(members)
        if MIN_SIZE <= len(members) <= MAX_SIZE:
            sizes.append(len(members))
            if frac == 1.0:
                full += 1
                covered_any.update(inside)
                modules[sid] = inside
            elif frac >= 0.8 and len(inside) >= MIN_SIZE:
                near += 1
                covered_any.update(inside)
                modules.setdefault(sid, inside)
    rows.update({
        "genes_in_source": len(genes_in_db),
        "of_them_measured": len(genes_in_db & measured),
        "of_them_perturbed": len(genes_in_db & sub),
        "sets_size_4_80": len(sizes),
        "fully_perturbed_modules": full,
        "modules_80pct_perturbed": near,
        "subsystem_genes_in_such_modules": len(covered_any),
    })
    return rows, modules


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    args = ap.parse_args()
    sub_arr, genes = subsystem(args.line)
    sub, measured = set(sub_arr), set(genes)
    print(f"[{args.line}] subsystem: {len(sub)} genes perturbed and measured, "
          f"{len(measured)} genes measured")

    sources = all_sources()
    rows, all_modules = [], {}
    for name, sets in sources.items():
        r, mods = score_source(name, sets, sub, measured)
        rows.append(r)
        all_modules[name] = mods
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))

    # what each pathway source adds beyond the complexes Stage 1 already had
    base = set().union(*all_modules["complexes (CORUM/hu.MAP)"].values()) if all_modules[
        "complexes (CORUM/hu.MAP)"] else set()
    add = []
    union = set(base)
    for name in [k for k in sources if k != "complexes (CORUM/hu.MAP)"]:
        g = set().union(*all_modules[name].values()) if all_modules[name] else set()
        union |= g
        add.append({"source": name, "genes_in_modules": len(g),
                    "new_vs_complexes": len(g - base)})
    add.append({"source": "union of all four", "genes_in_modules": len(union),
                "new_vs_complexes": len(union - base)})
    add_df = pd.DataFrame(add)
    print(add_df.to_string(index=False))

    # the modules themselves, for the per-module MRA pilot
    keep = {f"{src}:{sid}": m for src, mods in all_modules.items() for sid, m in mods.items()
            if len(m) >= MIN_SIZE}
    sizes = np.array([len(m) for m in keep.values()])
    print(f"\n{len(keep)} usable modules, size median {np.median(sizes):.0f} "
          f"(IQR {np.quantile(sizes, .25):.0f}-{np.quantile(sizes, .75):.0f}), "
          f"covering {len(union)} of {len(sub)} subsystem genes "
          f"({len(union) / len(sub):.1%})")

    out = {"line": args.line, "subsystem_genes": len(sub), "by_source": rows,
           "added_over_complexes": add, "n_modules": len(keep),
           "module_size_median": float(np.median(sizes)),
           "subsystem_genes_covered": len(union),
           "subsystem_fraction_covered": len(union) / len(sub)}
    with open(REPORTS / f"stage1p_modules_{args.line}.json", "w") as fh:
        json.dump(out, fh, indent=1)
    pd.DataFrame([{"module": k, "n_genes": len(v), "genes": " ".join(v)}
                  for k, v in sorted(keep.items(), key=lambda kv: -len(kv[1]))]
                 ).to_csv(REPORTS / f"stage1p_modules_{args.line}.csv", index=False)
    np.savez_compressed(PROC / f"{args.line}_pathway_modules.npz",
                        names=np.array(list(keep)),
                        members=np.array([" ".join(v) for v in keep.values()]))
    print(f"wrote reports/stage1p_modules_{args.line}.json/csv, "
          f"data/proc/{args.line}_pathway_modules.npz")


if __name__ == "__main__":
    main()
