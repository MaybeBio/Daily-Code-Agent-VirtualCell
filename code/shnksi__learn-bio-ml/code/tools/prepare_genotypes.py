"""Extract a compact 1000 Genomes chr22 AFR/EUR genotype panel for population-shift labs."""
from pathlib import Path
import sys
import numpy as np


def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "learn-genomics" / "labs" / "data"
    dest = Path(__file__).resolve().parents[1] / "data" / "genotypes_chr22.npz"

    superpop = {}
    for line in (src / "superpop.txt").read_text().splitlines()[1:]:
        iid, sp = line.split()
        if sp in ("AFR", "EUR"):
            superpop[iid] = 1 if sp == "AFR" else 0

    ids, pop, rows = [], [], []
    with (src / "chr22_qc.raw").open() as f:
        header = f.readline().split()
        snp_names = header[6:]
        for line in f:
            parts = line.split()
            iid = parts[1]
            if iid not in superpop:
                continue
            vals = np.array([np.nan if v == "NA" else float(v) for v in parts[6:]], dtype=np.float32)
            ids.append(iid)
            pop.append(superpop[iid])
            rows.append(vals)

    geno = np.stack(rows)
    pop = np.array(pop, dtype=np.int64)
    # Keep complete biallelic SNPs with overall MAF >= 0.05, then evenly thin to 256 markers.
    complete = np.isfinite(geno).all(axis=0)
    af = np.where(complete, np.nanmean(geno, axis=0) / 2.0, 0.0)
    keep = np.flatnonzero(complete & (af >= 0.05) & (af <= 0.95))
    chosen = keep[np.linspace(0, len(keep) - 1, 256, dtype=int)]
    dosages = geno[:, chosen].astype(np.int8)
    selected_snps = np.array([snp_names[i] for i in chosen])

    np.savez_compressed(
        dest,
        dosages=dosages,
        ancestry=pop,
        sample_ids=np.array(ids),
        snps=selected_snps,
    )
    print(f"Wrote {dest}: dosages={dosages.shape}, AFR={(pop==1).sum()}, EUR={(pop==0).sum()}, bytes={dest.stat().st_size}")


if __name__ == "__main__":
    main()
