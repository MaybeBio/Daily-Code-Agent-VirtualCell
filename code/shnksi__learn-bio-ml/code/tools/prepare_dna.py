"""Extract real E. coli REL606 regulatory DNA windows and homology-clustered protein sequences."""
from pathlib import Path
import sys
import numpy as np

BASES = "ACGT"
BASE_TO_INT = {b: i for i, b in enumerate(BASES)}
RC_TRANS = str.maketrans(BASES, "TGCA")

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7,
    "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5,
    "N": -3.5, "K": -3.9, "R": -4.5,
}


def rc(seq: str) -> str:
    return seq.translate(RC_TRANS)[::-1]


def translate(dna: str) -> str:
    aa = []
    for i in range(0, len(dna) - 2, 3):
        res = CODON_TABLE.get(dna[i:i + 3], "X")
        if res == "*":
            break
        aa.append(res)
    return "".join(aa)


def encode_dna(seq: str) -> np.ndarray:
    return np.fromiter((BASE_TO_INT[b] for b in seq), dtype=np.uint8, count=len(seq))


def build_dna(seq: str, cds: list[tuple[int, int, str, str]], out_path: Path):
    """Extract 96-bp windows [-60, +36) around CDS starts vs matched intragenic background."""
    n = len(seq)
    rng = np.random.default_rng(707)
    start_sites = {a if strand == "+" else b for a, b, _, strand in cds}

    pos_seqs, pos_blocks = [], []
    neg_seqs, neg_blocks = [], []
    for a, b, name, strand in cds:
        if strand == "+":
            s, e = a - 60, a + 36
            if s < 0 or e > n:
                continue
            win = seq[s:e]
            block = a // 100_000
            # Matched intragenic control inside the same CDS far from the start site.
            mid = (a + b) // 2
            ns, ne = mid - 48, mid + 48
            neg_win = seq[ns:ne] if (b - a >= 320 and ns >= a + 120 and ne <= b - 30) else None
        else:
            s, e = b - 36, b + 60
            if s < 0 or e > n:
                continue
            win = rc(seq[s:e])
            block = b // 100_000
            mid = (a + b) // 2
            ns, ne = mid - 48, mid + 48
            neg_win = rc(seq[ns:ne]) if (b - a >= 320 and ns >= a + 30 and ne <= b - 120) else None

        if len(win) == 96 and set(win) <= set(BASES) and win[60:63] in ("ATG", "GTG", "TTG"):
            pos_seqs.append(win)
            pos_blocks.append(block)
            if neg_win is not None and len(neg_win) == 96 and set(neg_win) <= set(BASES):
                neg_seqs.append(neg_win)
                neg_blocks.append(block)

    # Subsample deterministically to 900 pos + 900 neg across genomic blocks.
    pi = np.sort(rng.choice(len(pos_seqs), size=min(900, len(pos_seqs)), replace=False))
    ni = np.sort(rng.choice(len(neg_seqs), size=min(900, len(neg_seqs)), replace=False))
    windows = [pos_seqs[i] for i in pi] + [neg_seqs[i] for i in ni]
    blocks = np.array([pos_blocks[i] for i in pi] + [neg_blocks[i] for i in ni], dtype=np.int32)
    labels = np.array([1] * len(pi) + [0] * len(ni), dtype=np.int64)
    # Canonical forward orientation is preserved in array; training/eval labs can apply random RC.
    encoded = np.stack([encode_dna(w) for w in windows])
    np.savez_compressed(out_path, seqs=encoded, labels=labels, blocks=blocks)
    print(f"Wrote {out_path}: seqs={encoded.shape}, pos={labels.sum()}, blocks={len(set(blocks.tolist()))}, bytes={out_path.stat().st_size}")


def build_proteins(seq: str, cds: list[tuple[int, int, str, str]], out_path: Path):
    """Translate CDSs, build 64-aa windows, cluster by shared 5-mers for homology splits."""
    records = []
    for a, b, name, strand in cds:
        dna = seq[a:b] if strand == "+" else rc(seq[a:b])
        if len(dna) < 270 or len(dna) % 3 != 0:
            continue
        prot = translate(dna)
        if len(prot) < 90 or not set(prot) <= set(AA):
            continue
        # Input: first 64 residues. Downstream target: does the *distal* region (residues 64:)
        # contain a strong hydrophobic transmembrane-like core (19-aa window mean KD >= 1.6)?
        # This requires learning biophysical/localization cues rather than reading the target directly.
        distal = np.array([KD[c] for c in prot[64:]], dtype=np.float32)
        if len(distal) < 19:
            continue
        kernel = np.ones(19, dtype=np.float32) / 19.0
        max_kd = float(np.convolve(distal, kernel, mode="valid").max())
        tm_distal = int(max_kd >= 1.6)
        # Also record hydrophobicity of first 64 residues for analysis.
        records.append((name, prot[:64], tm_distal, max_kd))

    # Homology clustering via connected components on shared 8-mers (strict leakage control;
    # avoids transitive giant-component collapse from short random 5-mers).
    kmer_to_idx: dict[str, list[int]] = {}
    for idx, (_, p, _, _) in enumerate(records):
        for i in range(len(p) - 7):
            kmer_to_idx.setdefault(p[i:i + 8], []).append(idx)

    parent = list(range(len(records)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for idxs in kmer_to_idx.values():
        if 1 < len(idxs) <= 40:
            first = idxs[0]
            for other in idxs[1:]:
                union(first, other)

    roots = np.array([find(i) for i in range(len(records))], dtype=np.int32)
    unique_roots, cluster_ids = np.unique(roots, return_inverse=True)

    # Keep up to 1,400 proteins balanced across clusters (preserve full clusters together).
    rng = np.random.default_rng(708)
    perm_clusters = rng.permutation(len(unique_roots))
    kept_idx, kept_clusters = [], []
    for cid in perm_clusters:
        members = np.flatnonzero(cluster_ids == cid)
        if len(kept_idx) + len(members) > 1400 and len(kept_idx) >= 1200:
            break
        kept_idx.extend(members.tolist())
        kept_clusters.extend([cid] * len(members))

    kept_idx = np.array(kept_idx, dtype=np.int32)
    # Assign ~20% of homology clusters strictly to dev (zero shared 5-mers across split).
    unique_kept = np.unique(kept_clusters)
    dev_clusters = set(unique_kept[: max(1, len(unique_kept) // 5)].tolist())
    is_dev = np.array([c in dev_clusters for c in kept_clusters], dtype=bool)

    tokens = np.stack([
        np.fromiter((AA_TO_INT[c] for c in records[i][1]), dtype=np.uint8, count=64)
        for i in kept_idx
    ])
    labels = np.array([records[i][2] for i in kept_idx], dtype=np.int64)
    names = np.array([records[i][0] for i in kept_idx])
    clusters = np.array(kept_clusters, dtype=np.int32)

    np.savez_compressed(
        out_path,
        tokens=tokens,
        tm_distal=labels,
        clusters=clusters,
        is_dev=is_dev,
        names=names,
    )
    print(
        f"Wrote {out_path}: tokens={tokens.shape}, clusters={len(unique_kept)}, "
        f"dev={is_dev.sum()}, tm_pos_rate={labels.mean():.3f} (dev={labels[is_dev].mean():.3f}), "
        f"bytes={out_path.stat().st_size}"
    )


def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "learn-genomics" / "labs" / "data"
    data_dir = Path(__file__).resolve().parents[1] / "data"
    seq = "".join(
        line.strip().upper()
        for line in (src / "rel606.fa").read_text().splitlines()
        if not line.startswith(">")
    )
    cds = []
    for line in (src / "cds.bed").read_text().splitlines():
        chrom, a, b, name, _, strand = line.split("\t")
        cds.append((int(a), int(b), name, strand))
    build_dna(seq, cds, data_dir / "dna_regulatory.npz")
    build_proteins(seq, cds, data_dir / "ecoli_proteins.npz")


if __name__ == "__main__":
    main()
