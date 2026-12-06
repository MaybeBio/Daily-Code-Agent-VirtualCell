"""Stage 68.0 — where each CRISPRi guide can base-pair with RNA the assay reads.

Guide RNAs bound to their complementary RNA block reverse transcription
(Nat Biotechnol 2026, s41587-026-03291-1) and so fake a knockdown. Shown for
RNA-targeting CRISPR and RT-qPCR only; Stage 68 asks whether a version of it
exists in CRISPRi Perturb-seq. This annotates every guide of the dual-sgRNA
CRISPRi library 1+2 (Replogle 2022 eLife, supp. 4) — the library of the
Replogle K562/RPE1 screens (2,264/2,273 sgID_AB of K562 essential match it)
and, by its GENE_<transcript>_A|_B naming, of the VCC 2025 H1 screen.

Per guide (matching on the 19 nt 3' of the protospacer: position 1 is the
library's U6 G, not always genomic):
  sense_hit / anti_hit   the spacer, or its reverse complement, occurs in a
                         mature transcript of the target gene (GENCODE v46).
                         anti_hit = the guide RNA is complementary to the mRNA.
  anti_pos5              smallest distance of that site from a transcript 5' end
  probe_ov               longest stretch the guide can pair with on one of the
                         target's 10x Flex probe sites (v1.0.1 and v1.1.0)
  probe_off              other genes whose Flex probe site carries >=15 nt
                         complementary to the guide

    python -m src.stage68_guides

Writes data/proc/stage68_guides.tsv (one row per guide) and
data/proc/stage68_targets.tsv (one row per library entry, A and B rolled up).
"""
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw/guides")
PROC = Path("data/proc")
LIB = RAW / "elife-81856-supp4-v2.xlsx"
TX = RAW / "gencode.v46.transcripts.fa.gz"
PROBES = {"v1.0.1": RAW / "Chromium_Human_Transcriptome_Probe_Set_v1.0.1_GRCh38-2020-A.csv",
          "v1.1.0": RAW / "Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv"}
SEED = 15                       # min stretch for an off-target probe call
RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(RC)[::-1]


def longest_common(a, b):
    """Longest common substring length (both short)."""
    best = 0
    for i in range(len(a)):
        for L in range(len(a) - i, best, -1):
            if a[i:i + L] in b:
                best = L
                break
    return best


def load_transcripts():
    tx = defaultdict(list)                    # gene name -> [mature sequences]
    name, seq = None, []
    with gzip.open(TX, "rt") as f:
        for line in f:
            if line[0] == ">":
                if name:
                    tx[name].append("".join(seq))
                name, seq = line[1:].split("|")[5], []
            else:
                seq.append(line.strip())
    tx[name].append("".join(seq))
    return tx


def load_probes():
    out = {}
    for ver, p in PROBES.items():
        d = pd.read_csv(p, comment="#")
        d = d[d.included.astype(str).str.upper() == "TRUE"].copy()
        d["gene"] = d.probe_id.str.split("|").str[1]
        out[ver] = d
    return out


def main():
    lib = pd.read_excel(LIB, sheet_name="library 1+2")
    lib = lib[lib.transcript != "negative_control"].reset_index(drop=True)
    rows = []
    for _, r in lib.iterrows():
        for ab in "AB":
            rows.append(dict(gene=r.gene, transcript=r.transcript, guide=ab,
                             sgID=r[f"sgID_{ab}"], protospacer=r[f"protospacer_{ab}"].upper()))
    g = pd.DataFrame(rows)
    g["spacer19"] = g.protospacer.str[1:]
    g["rc19"] = g.spacer19.map(rc)

    tx = load_transcripts()
    has_tx, sense, anti, pos5 = [], [], [], []
    for gene, s, a in zip(g.gene, g.spacer19, g.rc19):
        seqs = tx.get(gene, [])
        has_tx.append(bool(seqs))
        sense.append(any(s in q for q in seqs))
        hits = [q.find(a) for q in seqs if a in q]
        anti.append(bool(hits))
        pos5.append(min(hits) if hits else np.nan)
    g["gene_in_gencode"], g["sense_hit"], g["anti_hit"], g["anti_pos5"] = has_tx, sense, anti, pos5

    for ver, d in load_probes().items():
        by_gene = d.groupby("gene").probe_seq.apply(list).to_dict()
        seeds = defaultdict(set)              # 15-mer of a probe site -> genes
        for gene, ps in by_gene.items():
            for p in ps:
                for i in range(len(p) - SEED + 1):
                    seeds[p[i:i + SEED]].add(gene)
        ov, off = [], []
        for gene, a in zip(g.gene, g.rc19):
            ov.append(max((longest_common(a, p) for p in by_gene.get(gene, [])), default=0))
            hit = set().union(*(seeds.get(a[i:i + SEED], set())
                                for i in range(len(a) - SEED + 1))) - {gene}
            off.append(",".join(sorted(hit)))
        g[f"probe_ov_{ver}"], g[f"probe_off_{ver}"] = ov, off
        g[f"gene_in_probes_{ver}"] = g.gene.isin(by_gene)

    PROC.mkdir(exist_ok=True)
    g.to_csv(PROC / "stage68_guides.tsv", sep="\t", index=False)

    agg = dict(gene_in_gencode=("gene_in_gencode", "all"), n_sense=("sense_hit", "sum"),
               n_anti=("anti_hit", "sum"), anti_pos5_min=("anti_pos5", "min"))
    for ver in PROBES:
        agg[f"probe_ov_max_{ver}"] = (f"probe_ov_{ver}", "max")
        agg[f"n_probe_off_{ver}"] = (f"probe_off_{ver}", lambda s: sum(bool(x) for x in s))
    t = g.groupby(["gene", "transcript"], sort=False).agg(**agg).reset_index()
    t.to_csv(PROC / "stage68_targets.tsv", sep="\t", index=False)

    # summary
    print(f"guides {len(g)}  targets {len(t)}  gene in GENCODE v46 {g.gene_in_gencode.mean():.3f}")
    m = g[g.gene_in_gencode]
    print(f"in a mature transcript: sense {m.sense_hit.mean():.3f}  antisense {m.anti_hit.mean():.3f}"
          f"  neither {(~m.sense_hit & ~m.anti_hit).mean():.3f}")
    print(f"antisense site within 300 nt of a 5' end: {(m.anti_pos5 <= 300).mean():.3f}")
    print(f"targets with >=1 antisense guide: {(t.n_anti > 0).mean():.3f}")
    for ver in PROBES:
        c = g[g[f"gene_in_probes_{ver}"]]
        print(f"{ver}: guide pairs >=10 nt with own probe {(c[f'probe_ov_{ver}'] >= 10).mean():.4f}, "
              f">=15 nt {(c[f'probe_ov_{ver}'] >= 15).mean():.4f}; "
              f"off-target probe (>={SEED} nt) {(g[f'probe_off_{ver}'] != '').mean():.4f}")


if __name__ == "__main__":
    main()
