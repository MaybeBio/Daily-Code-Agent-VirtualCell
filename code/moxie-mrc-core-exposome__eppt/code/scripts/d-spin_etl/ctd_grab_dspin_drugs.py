#!/usr/bin/env python3
"""CTD chemical -> gene CSV batch exporter. Rules per client spec."""

import argparse
import csv
import difflib
import gzip
import os
import re
import unicodedata
import urllib.request

BASE = "https://ctdbase.org/reports/"
FILES = {"vocab": "CTD_chemicals.csv.gz", "ixns": "CTD_chem_gene_ixns.csv.gz"}
MOJI = {"Ôºà": "(", "Ôºâ": ")", "Ôºä": "-", "Ôºç": ":", "?": " "}

SALT_WORDS = {  # stripped right-to-left as fallback only
    "sodium",
    "potassium",
    "hydrochloride",
    "dihydrochloride",
    "hcl",
    "dihcl",
    "2hcl",
    "8hcl",
    "maleate",
    "fumarate",
    "mesylate",
    "besilate",
    "citrate",
    "tosylate",
    "ditosylate",
    "pamoate",
    "sulfate",
    "acetate",
    "trihydrate",
    "monohydrate",
    "hydrate",
    "disodium",
    "salt",
    "hydrobromide",
    "phosphate",
    "succinate",
    "tartrate",
    "nitrate",
}
PREFIX_RE = re.compile(r"^\(\s*[-\u2212+]\s*\)\s*|^\((?:r|s|rs|dl|d|l)\)\s*", re.I)
DOSE_RE = re.compile(r"^\d+(\.\d+)?\s*(nm|um|mm|mg|ug|ml)\d*$", re.I)


def fix_moji(s):
    for k, v in MOJI.items():
        s = s.replace(k, v)
    if any(ord(c) > 127 for c in s):
        for enc in ("mac_roman", "cp1252"):
            try:
                t = s.encode(enc).decode("utf-8")
                if not any(unicodedata.category(c) == "Cc" for c in t):
                    s = t
                break
            except Exception:
                pass
    return re.sub(r"\s+", " ", s).strip()


def norm(s):
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9]+", " ", s)).strip()


def parse_row(raw):
    """Return cleaned components: strips _CD3, replicate idx, dose tokens."""
    s = re.sub(r"_?CD3(_\d+)?$", "", fix_moji(raw), flags=re.I)
    out = []
    for p in s.split("_"):
        if not p or p.upper() == "CD3":
            continue
        if p.isdigit() or DOSE_RE.match(p):
            continue
        out.append(p.strip())
    return out


# ---------- load CTD ----------
def read_gz(path, fname):
    with gzip.open(path, "rt", newline="", encoding="utf-8", errors="replace") as fh:
        header = None
        data_lines = []
        found_fields = False
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                if found_fields:
                    # field names may be on the line after "# Fields:"
                    stripped = line.lstrip("# ").strip()
                    if stripped:
                        header = stripped.split(",")
                        found_fields = False
                elif "Fields:" in line:
                    after = line.split("Fields:", 1)[1].strip()
                    if after:
                        header = after.split(",")
                    else:
                        found_fields = True
                continue
            if line.strip():
                data_lines.append(line)
    reader = csv.reader(data_lines)
    return header, [dict(zip(header, r)) for r in reader if r]


def load(cache):
    os.makedirs(cache, exist_ok=True)
    for k, f in FILES.items():
        p = os.path.join(cache, f)
        if not os.path.exists(p):
            print(f"downloading {f} ...", flush=True)
            urllib.request.urlretrieve(BASE + f, p)
    _, voc = read_gz(os.path.join(cache, FILES["vocab"]), "vocab")
    _, ixn = read_gz(os.path.join(cache, FILES["ixns"]), "ixns")
    by_name, by_syn, name_of, tree_of, kids = {}, {}, {}, {}, {}
    for r in voc:
        cid = r["ChemicalID"].strip().replace("MESH:", "")
        nm = r["ChemicalName"].strip()
        name_of[cid] = nm
        by_name.setdefault(norm(nm), cid)
        for s in re.split(r"\|", r.get("MESHSynonyms") or "") + re.split(
            r"\|", r.get("CTDCuratedSynonyms") or ""
        ):
            if s.strip():
                by_syn.setdefault(norm(s), cid)
        tn = [
            t.strip() for t in re.split(r"\|", r.get("TreeNumbers") or "") if t.strip()
        ]
        tree_of[cid] = tn
        for t in tn:
            kids.setdefault(t, cid)
    genes = {}
    for r in ixn:
        genes.setdefault(r["ChemicalID"].strip(), []).append(r)
    return by_name, by_syn, name_of, tree_of, kids, genes


# ---------- resolution cascade ----------
def variants(name):
    v, seen = [], set()

    def add(x):
        x = x.strip(" .,")
        if x and norm(x) not in seen:
            seen.add(norm(x))
            v.append(x)

    base = PREFIX_RE.sub("", name)
    add(base)
    add(re.sub(r"\s*\([^)]*\)", "", base).strip())  # drop (code) aliases
    for b in [base, re.sub(r"\s*\([^)]*\)", "", base).strip()]:
        toks = b.split()
        i = len(toks)
        while i > 1 and toks[i - 1].lower().rstrip(".,") in SALT_WORDS:
            i -= 1
            add(" ".join(toks[:i]))  # rule 1: less detail
    return v


def resolve(name, by_name, by_syn):
    for cand in variants(name):  # rules 1+2
        for table, how in ((by_name, "exact"), (by_syn, "synonym")):
            if norm(cand) in table:
                return table[norm(cand)], how, name_of_cache[table[norm(cand)]]
    flat = [norm(c) for c in variants(name)]
    hits = difflib.get_close_matches(flat[0], list(by_name), n=1, cutoff=0.92)
    if hits:
        return by_name[hits[0]], "fuzzy", name_of_cache[by_name[hits[0]]]
    return None, "missing", ""


def pick_ancestor(cid, tree_of, kids, genes, min_depth=2):
    """Rule 3: deepest (most specific) ancestor that actually has gene data."""
    best = None
    for tn in tree_of.get(cid, []):
        segs = tn.split(".")[:-1]
        for d in range(len(segs), 0, -1):
            a = kids.get(".".join(segs[:d]))
            if not a or d < min_depth or a == cid:
                continue
            n = len(genes.get(a, []))
            if n == 0:
                continue
            cand = (-d, n, a)  # deepest first, then fewest ixns
            if best is None or cand < best:
                best = cand
    return (best[2], -best[0], best[1]) if best else (None, 0, 0)


# ---------- output ----------
def safe(s):
    return re.sub(r'[\\/:*?"<>|]+', "_", s).strip()[:180]


def write_genes(path, chemicals, rows):
    """Write gene CSV. chemicals is a list of (cid, cname) tuples."""
    agg = {}
    for r in rows:
        g = (r["Gene Symbol"], r["GeneID"])
        e = agg.setdefault(g, {"n": 0, "tax": set()})
        e["n"] += 1
        if r.get("Organism"):
            e["tax"].add(r["Organism"])
    cname = "|".join(c for _, c in chemicals)
    cid = "|".join(c for c, _ in chemicals)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "ChemicalName",
                "ChemicalID",
                "Gene Symbol",
                "GeneID",
                "Interactions",
                "Organisms",
            ]
        )
        for (sym, gid), e in sorted(agg.items(), key=lambda x: (-x[1]["n"], x[0][0])):
            w.writerow([cname, cid, sym, gid, e["n"], "|".join(sorted(e["tax"]))])
    return len(agg)


def read_input_lines(path):
    """Read lines from .txt, .csv, or .rtf (stripping RTF markup)."""
    raw = open(path, encoding="utf-8", errors="replace").read()
    if path.lower().endswith(".rtf"):
        raw = re.sub(r"\\'[0-9a-fA-F]{2}", " ", raw)  # hex escapes -> space
        raw = re.sub(r"\\[a-zA-Z]+\d*\s?", " ", raw)  # control words
        raw = re.sub(r"[{}]+", " ", raw)  # braces
        raw = re.sub(r"\\[^a-zA-Z]", " ", raw)  # lone backslash
    if path.lower().endswith(".csv"):
        reader = csv.reader(raw.splitlines())
        return [row[0].strip() for row in reader if row and row[0].strip()][
            1:
        ]  # skip header
    return [l.strip() for l in raw.splitlines() if l.strip()]


DSPIN = "path/to/ds-spin"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", default=os.path.join(DSPIN, "chemicals.csv"))
    ap.add_argument("--out", default=os.path.join(DSPIN, "ctd_output"))
    ap.add_argument("--cache", default=os.path.join(DSPIN, "ctd_bulk"))
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    global name_of_cache
    by_name, by_syn, name_of_cache, tree_of, kids, genes = load(a.cache)

    man, seen = [], {}
    for raw in read_input_lines(a.list):
        comps = parse_row(raw)
        if not comps or comps[0].upper() == "CONTROL":
            man.append([raw, "", "skipped_control", "", "", "", "", "", ""])
            continue
        fname_base = safe("_".join(comps))

        # Resolve each component and collect gene data
        resolved = []  # list of (cid, cname, gene_rows)
        notes = []
        for comp in comps:
            cid, how, cn = resolve(comp, by_name, by_syn)
            if cid and not genes.get(cid):
                anc, depth, nx = pick_ancestor(cid, tree_of, kids, genes)
                if anc:
                    cid, cn, how = anc, name_of_cache[anc], "ancestor"
                else:
                    notes.append(f"'{cn}' no data")
                    cid = None
            if cid:
                resolved.append((cid, cn, genes[cid]))

        if not resolved:
            # None of the components had gene data
            how_summary = "missing"
            cn_summary = ""
            cid_summary = ""
            if notes:
                how_summary = "no_data"
            row = [
                raw,
                fname_base,
                how_summary,
                cid_summary,
                cn_summary,
                "",
                "",
                "",
                "; ".join(notes),
            ]
        else:
            # Merge all gene rows and write combined CSV
            all_rows = []
            for cid, cn, gr in resolved:
                all_rows.extend(gr)
            chemicals = [(cid, cn) for cid, cn, _ in resolved]
            how_summary = (
                "combo"
                if len(resolved) > 1
                else ("ancestor" if any("ancestor" in n for n in notes) else "exact")
            )
            cn_summary = "|".join(cn for _, cn, _ in resolved)
            cid_summary = "|".join(cid for cid, _, _ in resolved)
            path = os.path.join(a.out, fname_base + ".csv")
            n_genes = write_genes(path, chemicals, all_rows) if not a.dry_run else 0
            row = [
                raw,
                fname_base,
                how_summary,
                cid_summary,
                cn_summary,
                os.path.abspath(path) if not a.dry_run else "",
                n_genes,
                len(all_rows),
                "; ".join(notes),
            ]

        if fname_base in seen:
            row[8] = (row[8] + " dup").strip()
        seen[fname_base] = 1
        man.append(row)
    manifest_path = os.path.join(a.out, "manifest.csv")
    with open(manifest_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "raw_name",
                "cleaned",
                "resolution",
                "mesh_id",
                "ctd_name",
                "file",
                "n_genes",
                "n_interactions",
                "note",
            ]
        )
        w.writerows(man)
    from collections import Counter

    print(Counter(r[2] for r in man))
    print(f"manifest written to {manifest_path}")


if __name__ == "__main__":
    main()
