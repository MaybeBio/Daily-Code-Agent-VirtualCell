"""Vitiligo baseline single-cell & 3D-skin pseudobulk builders from local GEO data.

Constructs reproducible baseline expression dictionaries (uppercase HGNC gene symbols -> raw
or library-normalized counts) for CellGemma Gate 1 benchmarking and virtual screening:
1. `gse272551_mel300b_dmso`: 3D human epidermal skin + melanocytes (MatTek MEL-300-B) 72h DMSO controls.
2. `gse203262_lesional_tcells`: Intraepidermal lesional (`-2`) CD3D/CD8A+ T cells across 6 vitiligo patients.
3. `gse203262_lesional_keratinocytes`: Lesional (`-2`) KRT14/KRT5+ keratinocytes across 6 vitiligo patients.
4. `gse203262_lesional_epidermis`: Pooled lesional (`-2`) epidermis across 6 vitiligo patients.
5. `gse231794_pv_pbmc_cd8`: Progressive NSV patient PBMC CD3D+CD8A+ T cells across PV1-PV5.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import tarfile
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import mmread

from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_HGNC_PATH = Path("data/geo/hgnc_complete_set.txt")
DEFAULT_GSE272551_DIR = Path("data/geo/GSE272551")
DEFAULT_GSE203262_DIR = Path("data/geo/GSE203262")
DEFAULT_GSE231794_TAR = Path("data/geo/GSE231794/GSE231794_RAW.tar")
DEFAULT_BASELINES_CACHE = Path("data/cache/cellgemma/vitiligo_baselines.json")
DEFAULT_IMMUNOME_BASELINES_CACHE = Path("data/cache/cellgemma/vitiligo_immunome_baselines.json")

IMMUNOME_LINEAGES: tuple[str, ...] = (
    "cd8",
    "cd4",
    "treg",
    "nk",
    "mono_dc",
    "bcell",
)

IMMUNOME_LINEAGE_LABELS: dict[str, str] = {
    "cd8": "CD8+ Cytotoxic T Cells",
    "cd4": "CD4+ Helper T Cells",
    "treg": "Regulatory T Cells (Treg)",
    "nk": "Natural Killer (NK) Cells",
    "mono_dc": "Monocytes & Dendritic Cells",
    "bcell": "B Cells",
}

GSE231794_PV_DONORS: tuple[str, ...] = ("pv1", "pv2", "pv3", "pv4", "pv5")
GSE231794_HC_DONORS: tuple[str, ...] = ("hc1", "hc2", "hc3")
GSE231794_ALL_DONORS: tuple[str, ...] = GSE231794_PV_DONORS + GSE231794_HC_DONORS

# Verified DMSO 72h control column indices (0-based after gene column) in GSE272551:
# Plate 1 (Low GF DMSO 72h): MEL300B_7, MEL300B_8, MEL300B_9 -> indices 0, 1, 2
# Plate 4 (High GF DMSO 72h): MEL300B_37, MEL300B_38, MEL300B_39 -> indices 12, 13, 14
_GSE272551_DMSO_72H_COLS: tuple[int, ...] = (0, 1, 2, 12, 13, 14)


@dataclass(frozen=True)
class BaselineProfile:
    """A vitiligo baseline transcriptional state for CellGemma perturbation prompting."""

    baseline_id: str
    title: str
    source_gse: str
    tissue_context: str
    n_cells_or_samples: int
    n_donors: int
    raw_counts: dict[str, float]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> BaselineProfile:
        return cls(
            baseline_id=str(data["baseline_id"]),
            title=str(data["title"]),
            source_gse=str(data["source_gse"]),
            tissue_context=str(data["tissue_context"]),
            n_cells_or_samples=int(data["n_cells_or_samples"]),
            n_donors=int(data["n_donors"]),
            raw_counts={str(k): float(v) for k, v in data["raw_counts"].items()},
        )


@dataclass(frozen=True)
class GroundTruthDEG:
    """Observed differential expression readout for a single gene in a held-out GEO perturbation."""

    gene: str
    log2fc: float
    padj: float
    pvalue: float
    base_mean: float


def load_hgnc_ensembl_map(hgnc_path: Path = DEFAULT_HGNC_PATH) -> dict[str, str]:
    """Load Ensembl gene ID -> uppercase HGNC gene symbol map."""
    mapping: dict[str, str] = {}
    if not hgnc_path.is_file():
        logger.warning("HGNC mapping not found at %s", hgnc_path)
        return mapping
    with open(hgnc_path, encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            ens = (row.get("ensembl_gene_id") or "").strip()
            sym = (row.get("symbol") or "").strip().upper()
            if ens and sym:
                mapping[ens] = sym
    return mapping


def load_gse272551_ground_truth(
    gse272551_dir: Path = DEFAULT_GSE272551_DIR,
) -> dict[str, dict[str, GroundTruthDEG]]:
    """Load observed 72h DESeq2 differential expression tables for Crisaborole and PF-07038124."""
    files = {
        "crisaborole": gse272551_dir / "GSE272551_Crisa_vs_DMSO_72h_CSV.csv.gz",
        "PF-07038124": gse272551_dir / "GSE272551_PDE4_vs_DMSO_72h_CSV.csv.gz",
    }
    out: dict[str, dict[str, GroundTruthDEG]] = {}
    for drug_key, path in files.items():
        if not path.is_file():
            raise FileNotFoundError(f"GSE272551 ground truth table missing: {path}")
        degs: dict[str, GroundTruthDEG] = {}
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                sym = (row.get("gene_symbol") or "").strip().upper()
                if not sym or sym == "NA":
                    continue
                try:
                    lfc = float(row["log2FoldChange"])
                    padj = float(row["padj"]) if row.get("padj") not in (None, "", "NA") else 1.0
                    pval = (
                        float(row["pvalue"]) if row.get("pvalue") not in (None, "", "NA") else 1.0
                    )
                    base_mean = float(row.get("baseMean") or 0.0)
                except (KeyError, ValueError):
                    continue
                prev = degs.get(sym)
                if prev is None or abs(lfc) > abs(prev.log2fc):
                    degs[sym] = GroundTruthDEG(
                        gene=sym,
                        log2fc=lfc,
                        padj=padj,
                        pvalue=pval,
                        base_mean=base_mean,
                    )
        out[drug_key] = degs
    return out


def load_gse272551_dmso_baseline(
    gse272551_dir: Path = DEFAULT_GSE272551_DIR,
    hgnc_path: Path = DEFAULT_HGNC_PATH,
) -> BaselineProfile:
    """Build MEL-300-B 3D human epidermal/melanocyte DMSO 72h baseline expression dictionary."""
    matrix_path = gse272551_dir / "GSE272551_Normalized_count_matrix_all_samples.csv.gz"
    if not matrix_path.is_file():
        raise FileNotFoundError(f"GSE272551 normalized count matrix missing: {matrix_path}")
    ens_to_sym = load_hgnc_ensembl_map(hgnc_path)

    counts: dict[str, float] = {}
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if len(header) < 16:
            raise ValueError(f"Unexpected GSE272551 column count: {len(header)}")
        for row in reader:
            ens = row[0].split(".")[0].strip()
            sym = ens_to_sym.get(ens)
            if not sym:
                continue
            try:
                vals = [float(row[1 + idx]) for idx in _GSE272551_DMSO_72H_COLS]
            except (ValueError, IndexError):
                continue
            mean_val = float(np.mean(vals))
            if mean_val > 0.0:
                counts[sym] = counts.get(sym, 0.0) + mean_val

    return BaselineProfile(
        baseline_id="gse272551_mel300b_dmso",
        title="MatTek MEL-300-B 3D Human Skin + Melanocytes (DMSO 72h Control)",
        source_gse="GSE272551",
        tissue_context="primary_3d_epidermis_melanocytes",
        n_cells_or_samples=len(_GSE272551_DMSO_72H_COLS),
        n_donors=2,
        raw_counts=counts,
    )


def load_gse203262_lesional_profiles(
    gse203262_dir: Path = DEFAULT_GSE203262_DIR,
) -> list[BaselineProfile]:
    """Pseudobulk lesional (`-2`) T cells, keratinocytes, and whole epidermis from GSE203262."""
    archives = sorted(gse203262_dir.glob("GSE203262_Pt*_processed.tar.gz"))
    if not archives:
        raise FileNotFoundError(f"No GSE203262 patient archives found in {gse203262_dir}")

    t_sums: dict[str, float] = {}
    kc_sums: dict[str, float] = {}
    epi_sums: dict[str, float] = {}
    n_t = 0
    n_kc = 0
    n_epi = 0

    for archive in archives:
        with tarfile.open(archive, "r:gz") as tar:
            bc_mem = next(m for m in tar.getmembers() if "barcodes.tsv" in m.name)
            gn_mem = next(m for m in tar.getmembers() if "genes.tsv" in m.name)
            mx_mem = next(m for m in tar.getmembers() if "matrix.mtx" in m.name)

            bc_file = tar.extractfile(bc_mem)
            gn_file = tar.extractfile(gn_mem)
            mx_file = tar.extractfile(mx_mem)
            if bc_file is None or gn_file is None or mx_file is None:
                continue

            bcs = bc_file.read().decode("utf-8").strip().splitlines()
            genes = [
                (line.split("\t")[1] if "\t" in line else line).strip().upper()
                for line in gn_file.read().decode("utf-8").strip().splitlines()
            ]
            g2i = {g: i for i, g in enumerate(genes)}
            mtx = mmread(mx_file).tocsr()
            if mtx.shape[0] != len(genes):
                mtx = mtx.T.tocsr()

            is_ls = np.array([b.strip().endswith("-2") for b in bcs], dtype=bool)
            if not is_ls.any():
                continue

            cd3 = (
                mtx[g2i["CD3D"]].toarray().ravel() > 0
                if "CD3D" in g2i
                else np.zeros(len(bcs), dtype=bool)
            )
            cd8 = (
                mtx[g2i["CD8A"]].toarray().ravel() > 0
                if "CD8A" in g2i
                else np.zeros(len(bcs), dtype=bool)
            )
            krt14 = (
                mtx[g2i["KRT14"]].toarray().ravel() > 0
                if "KRT14" in g2i
                else np.zeros(len(bcs), dtype=bool)
            )
            krt5 = (
                mtx[g2i["KRT5"]].toarray().ravel() > 0
                if "KRT5" in g2i
                else np.zeros(len(bcs), dtype=bool)
            )

            t_mask = is_ls & (cd3 | cd8)
            kc_mask = is_ls & (krt14 | krt5) & (~t_mask)

            for mask, bucket in ((t_mask, t_sums), (kc_mask, kc_sums), (is_ls, epi_sums)):
                if not mask.any():
                    continue
                summed = np.asarray(mtx[:, mask].sum(axis=1)).ravel()
                nz = np.flatnonzero(summed > 0)
                for idx in nz:
                    sym = genes[int(idx)]
                    bucket[sym] = bucket.get(sym, 0.0) + float(summed[int(idx)])

            n_t += int(t_mask.sum())
            n_kc += int(kc_mask.sum())
            n_epi += int(is_ls.sum())

    return [
        BaselineProfile(
            baseline_id="gse203262_lesional_tcells",
            title="Vitiligo Lesional Epidermal T Cells (GSE203262, CD3D+/CD8A+)",
            source_gse="GSE203262",
            tissue_context="vitiligo_lesional_epidermal_tcells",
            n_cells_or_samples=n_t,
            n_donors=len(archives),
            raw_counts=t_sums,
        ),
        BaselineProfile(
            baseline_id="gse203262_lesional_keratinocytes",
            title="Vitiligo Lesional Epidermal Keratinocytes (GSE203262, KRT14+/KRT5+)",
            source_gse="GSE203262",
            tissue_context="vitiligo_lesional_keratinocytes",
            n_cells_or_samples=n_kc,
            n_donors=len(archives),
            raw_counts=kc_sums,
        ),
        BaselineProfile(
            baseline_id="gse203262_lesional_epidermis",
            title="Vitiligo Lesional Suction-Blister Epidermis Pseudobulk (GSE203262)",
            source_gse="GSE203262",
            tissue_context="vitiligo_lesional_epidermis",
            n_cells_or_samples=n_epi,
            n_donors=len(archives),
            raw_counts=epi_sums,
        ),
    ]


def load_gse231794_pbmc_profiles(
    gse231794_tar: Path = DEFAULT_GSE231794_TAR,
) -> list[BaselineProfile]:
    """Pseudobulk whole PBMCs and CD3D+CD8A+ T cells for HC (HC1-3) and PV (PV1-5) in GSE231794."""
    if not gse231794_tar.is_file():
        raise FileNotFoundError(f"GSE231794 archive missing: {gse231794_tar}")

    buckets: dict[str, dict[str, float]] = {
        "hc_all": {},
        "hc_cd8": {},
        "pv_all": {},
        "pv_cd8": {},
    }
    cell_counts = {"hc_all": 0, "hc_cd8": 0, "pv_all": 0, "pv_cd8": 0}
    donor_counts = {"hc": 0, "pv": 0}

    with tarfile.open(gse231794_tar, "r") as outer:
        members = sorted(
            [
                m
                for m in outer.getmembers()
                if ("_PV" in m.name or "_HC" in m.name) and m.name.endswith(".tar.gz")
            ],
            key=lambda m: m.name,
        )
        for mem in members:
            grp = "pv" if "_PV" in mem.name else "hc"
            extracted = outer.extractfile(mem)
            if extracted is None:
                continue
            raw_bytes = extracted.read()
            with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:gz") as inner:
                gn_mem = next(
                    (
                        m
                        for m in inner.getmembers()
                        if m.name.endswith(("genes.tsv", "features.tsv"))
                    ),
                    None,
                )
                mx_mem = next(
                    (m for m in inner.getmembers() if m.name.endswith("matrix.mtx")),
                    None,
                )
                if gn_mem is None or mx_mem is None:
                    continue
                gn_file = inner.extractfile(gn_mem)
                mx_file = inner.extractfile(mx_mem)
                if gn_file is None or mx_file is None:
                    continue

                genes = [
                    (line.split("\t")[1] if "\t" in line else line).strip().upper()
                    for line in gn_file.read().decode("utf-8").strip().splitlines()
                ]
                g2i = {g: i for i, g in enumerate(genes)}
                mtx = mmread(mx_file).tocsr()
                if mtx.shape[0] != len(genes):
                    mtx = mtx.T.tocsr()

                # Whole PBMC pseudobulk
                all_sum = np.asarray(mtx.sum(axis=1)).ravel()
                all_bucket = buckets[f"{grp}_all"]
                for idx in np.flatnonzero(all_sum > 0):
                    sym = genes[int(idx)]
                    all_bucket[sym] = all_bucket.get(sym, 0.0) + float(all_sum[int(idx)])
                cell_counts[f"{grp}_all"] += int(mtx.shape[1])
                donor_counts[grp] += 1

                # CD3D+ CD8A+ T cell pseudobulk
                if "CD3D" in g2i and "CD8A" in g2i:
                    cd3 = mtx[g2i["CD3D"]].toarray().ravel() > 0
                    cd8 = mtx[g2i["CD8A"]].toarray().ravel() > 0
                    mask = cd3 & cd8
                    if mask.any():
                        cd8_sum = np.asarray(mtx[:, mask].sum(axis=1)).ravel()
                        cd8_bucket = buckets[f"{grp}_cd8"]
                        for idx in np.flatnonzero(cd8_sum > 0):
                            sym = genes[int(idx)]
                            cd8_bucket[sym] = cd8_bucket.get(sym, 0.0) + float(cd8_sum[int(idx)])
                        cell_counts[f"{grp}_cd8"] += int(mask.sum())

    return [
        BaselineProfile(
            baseline_id="gse231794_pv_pbmc_cd8",
            title="Progressive Vitiligo Peripheral CD8+ T Cells (GSE231794, PV1-PV5)",
            source_gse="GSE231794",
            tissue_context="vitiligo_peripheral_pbmc_cd8",
            n_cells_or_samples=cell_counts["pv_cd8"],
            n_donors=donor_counts["pv"],
            raw_counts=buckets["pv_cd8"],
        ),
        BaselineProfile(
            baseline_id="gse231794_pv_pbmc_all",
            title="Progressive Vitiligo Whole PBMCs (GSE231794, PV1-PV5)",
            source_gse="GSE231794",
            tissue_context="vitiligo_peripheral_pbmc_all",
            n_cells_or_samples=cell_counts["pv_all"],
            n_donors=donor_counts["pv"],
            raw_counts=buckets["pv_all"],
        ),
        BaselineProfile(
            baseline_id="gse231794_hc_pbmc_cd8",
            title="Healthy Control Peripheral CD8+ T Cells (GSE231794, HC1-HC3)",
            source_gse="GSE231794",
            tissue_context="healthy_peripheral_pbmc_cd8",
            n_cells_or_samples=cell_counts["hc_cd8"],
            n_donors=donor_counts["hc"],
            raw_counts=buckets["hc_cd8"],
        ),
        BaselineProfile(
            baseline_id="gse231794_hc_pbmc_all",
            title="Healthy Control Whole PBMCs (GSE231794, HC1-HC3)",
            source_gse="GSE231794",
            tissue_context="healthy_peripheral_pbmc_all",
            n_cells_or_samples=cell_counts["hc_all"],
            n_donors=donor_counts["hc"],
            raw_counts=buckets["hc_all"],
        ),
    ]


def load_gse231794_pv_pbmc_cd8(
    gse231794_tar: Path = DEFAULT_GSE231794_TAR,
) -> BaselineProfile:
    """Pseudobulk CD3D+CD8A+ cytotoxic T cells across progressive NSV patients PV1-PV5 (GSE231794)."""
    for prof in load_gse231794_pbmc_profiles(gse231794_tar):
        if prof.baseline_id == "gse231794_pv_pbmc_cd8":
            return prof
    raise RuntimeError("gse231794_pv_pbmc_cd8 profile missing")


def compute_pseudobulk_log2fc(
    case: BaselineProfile,
    ctrl: BaselineProfile,
    target_sum: float = 10000.0,
    pseudocount: float = 0.05,
) -> dict[str, float]:
    """Compute library-size-normalized log2 fold-change (case vs. ctrl) over shared genes."""
    case_total = sum(v for v in case.raw_counts.values() if v > 0)
    ctrl_total = sum(v for v in ctrl.raw_counts.values() if v > 0)
    if case_total <= 0 or ctrl_total <= 0:
        return {}
    all_genes = set(case.raw_counts.keys()) | set(ctrl.raw_counts.keys())
    out: dict[str, float] = {}
    for g in all_genes:
        c_case = (case.raw_counts.get(g, 0.0) / case_total) * target_sum
        c_ctrl = (ctrl.raw_counts.get(g, 0.0) / ctrl_total) * target_sum
        if c_case > 0.0 or c_ctrl > 0.0:
            out[g.upper()] = float(np.log2((c_case + pseudocount) / (c_ctrl + pseudocount)))
    return out


_REQUIRED_BASELINE_IDS: tuple[str, ...] = (
    "gse272551_mel300b_dmso",
    "gse203262_lesional_tcells",
    "gse203262_lesional_keratinocytes",
    "gse203262_lesional_epidermis",
    "gse231794_pv_pbmc_cd8",
    "gse231794_pv_pbmc_all",
    "gse231794_hc_pbmc_cd8",
    "gse231794_hc_pbmc_all",
)


def load_all_vitiligo_baselines(
    cache_path: Path = DEFAULT_BASELINES_CACHE,
    force_rebuild: bool = False,
) -> dict[str, BaselineProfile]:
    """Load or build all vitiligo baseline profiles with persistent JSON caching."""
    if cache_path.is_file() and not force_rebuild:
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
        if all(bid in payload for bid in _REQUIRED_BASELINE_IDS):
            return {k: BaselineProfile.from_dict(v) for k, v in payload.items()}

    profiles: dict[str, BaselineProfile] = {}
    p_mel = load_gse272551_dmso_baseline()
    profiles[p_mel.baseline_id] = p_mel
    for prof in load_gse203262_lesional_profiles():
        profiles[prof.baseline_id] = prof
    for prof in load_gse231794_pbmc_profiles():
        profiles[prof.baseline_id] = prof

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(
        json.dumps({k: v.to_dict() for k, v in profiles.items()}, indent=2),
        encoding="utf-8",
    )
    logger.info("Cached %d vitiligo baseline profiles to %s", len(profiles), cache_path)
    return profiles


def _parse_gse231794_donor_id(member_name: str) -> tuple[str, str] | None:
    """Extract (disease_group, donor_id) such as ('pv', 'pv1') from a GSE231794 tar member."""
    upper = member_name.upper()
    for grp, donors in (("pv", GSE231794_PV_DONORS), ("hc", GSE231794_HC_DONORS)):
        for donor in donors:
            token = f"_{donor.upper()}_"
            if token in upper:
                return grp, donor
    return None


def _compute_pbmc_lineage_masks(
    mtx: Any,
    g2i: dict[str, int],
) -> dict[str, np.ndarray]:
    """Partition PBMC single cells into 6 mutually exclusive canonical immune lineages."""
    n_cells = int(mtx.shape[1])

    def has(gene: str) -> np.ndarray:
        if gene not in g2i:
            return np.zeros(n_cells, dtype=bool)
        return np.asarray(mtx[g2i[gene]].toarray().ravel() > 0, dtype=bool)

    cd3 = has("CD3D") | has("CD3E")
    cd8 = cd3 & (has("CD8A") | has("CD8B"))
    treg = cd3 & (~cd8) & (has("FOXP3") | (has("IL2RA") & has("CTLA4")))
    cd4 = cd3 & (~cd8) & (~treg) & (has("CD4") | has("IL7R"))
    nk = (~cd3) & (has("NKG7") | has("GNLY")) & (has("KLRD1") | has("NCAM1") | has("FCGR3A"))
    mono_dc = (
        (~cd3) & (~nk) & (has("LYZ") | has("S100A8") | has("CD14") | has("FCGR3A") | has("FCER1A"))
    )
    bcell = (~cd3) & (~nk) & (~mono_dc) & (has("MS4A1") | has("CD79A"))
    return {
        "cd8": cd8,
        "cd4": cd4,
        "treg": treg,
        "nk": nk,
        "mono_dc": mono_dc,
        "bcell": bcell,
    }


def load_gse231794_immunome_profiles(
    gse231794_tar: Path = DEFAULT_GSE231794_TAR,
) -> tuple[dict[str, BaselineProfile], dict[str, dict[str, int]]]:
    """Build 12 cell-type x disease baselines + 16 individual-donor baselines from GSE231794.

    Returns ``(profiles, donor_cell_counts)`` where ``donor_cell_counts[donor_id]`` holds
    per-lineage and total cell counts for each of the 8 human donors (PV1-PV5, HC1-HC3).
    """
    if not gse231794_tar.is_file():
        raise FileNotFoundError(f"GSE231794 archive missing: {gse231794_tar}")

    lineage_buckets: dict[tuple[str, str], dict[str, float]] = {
        (grp, lin): {} for grp in ("pv", "hc") for lin in IMMUNOME_LINEAGES
    }
    lineage_cells: dict[tuple[str, str], int] = {
        (grp, lin): 0 for grp in ("pv", "hc") for lin in IMMUNOME_LINEAGES
    }
    lineage_donors: dict[tuple[str, str], int] = {
        (grp, lin): 0 for grp in ("pv", "hc") for lin in IMMUNOME_LINEAGES
    }

    profiles: dict[str, BaselineProfile] = {}
    donor_cell_counts: dict[str, dict[str, int]] = {}

    with tarfile.open(gse231794_tar, "r") as outer:
        members = sorted(
            [m for m in outer.getmembers() if m.name.endswith(".tar.gz")],
            key=lambda m: m.name,
        )
        for mem in members:
            parsed = _parse_gse231794_donor_id(mem.name)
            if parsed is None:
                continue
            grp, donor_id = parsed
            extracted = outer.extractfile(mem)
            if extracted is None:
                continue
            raw_bytes = extracted.read()
            with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:gz") as inner:
                gn_mem = next(
                    (
                        m
                        for m in inner.getmembers()
                        if m.name.endswith(("genes.tsv", "features.tsv"))
                    ),
                    None,
                )
                mx_mem = next(
                    (m for m in inner.getmembers() if m.name.endswith("matrix.mtx")),
                    None,
                )
                if gn_mem is None or mx_mem is None:
                    continue
                gn_file = inner.extractfile(gn_mem)
                mx_file = inner.extractfile(mx_mem)
                if gn_file is None or mx_file is None:
                    continue

                genes = [
                    (line.split("\t")[1] if "\t" in line else line).strip().upper()
                    for line in gn_file.read().decode("utf-8").strip().splitlines()
                ]
                g2i = {g: i for i, g in enumerate(genes)}
                mtx = mmread(mx_file).tocsr()
                if mtx.shape[0] != len(genes):
                    mtx = mtx.T.tocsr()

                n_all = int(mtx.shape[1])
                masks = _compute_pbmc_lineage_masks(mtx, g2i)
                counts_row: dict[str, int] = {"all": n_all}

                # Individual donor whole-PBMC baseline
                all_sum = np.asarray(mtx.sum(axis=1)).ravel()
                donor_all_counts: dict[str, float] = {}
                for idx in np.flatnonzero(all_sum > 0):
                    sym = genes[int(idx)]
                    donor_all_counts[sym] = donor_all_counts.get(sym, 0.0) + float(
                        all_sum[int(idx)]
                    )
                grp_label = "Progressive Vitiligo" if grp == "pv" else "Healthy Control"
                donor_pbmc_id = f"gse231794_donor_{donor_id}_pbmc"
                profiles[donor_pbmc_id] = BaselineProfile(
                    baseline_id=donor_pbmc_id,
                    title=f"{grp_label} Donor {donor_id.upper()} Whole PBMCs (GSE231794)",
                    source_gse="GSE231794",
                    tissue_context=f"{grp}_donor_pbmc_all",
                    n_cells_or_samples=n_all,
                    n_donors=1,
                    raw_counts=donor_all_counts,
                )

                # Per-lineage pooled pseudobulks + donor-level CD8+ T-cell baseline
                for lin in IMMUNOME_LINEAGES:
                    mask = masks[lin]
                    n_lin = int(mask.sum())
                    counts_row[lin] = n_lin
                    if n_lin == 0:
                        continue
                    lin_sum = np.asarray(mtx[:, mask].sum(axis=1)).ravel()
                    nz = np.flatnonzero(lin_sum > 0)
                    pooled_bucket = lineage_buckets[(grp, lin)]
                    donor_lin_counts: dict[str, float] = {}
                    for idx in nz:
                        sym = genes[int(idx)]
                        val = float(lin_sum[int(idx)])
                        pooled_bucket[sym] = pooled_bucket.get(sym, 0.0) + val
                        if lin == "cd8":
                            donor_lin_counts[sym] = donor_lin_counts.get(sym, 0.0) + val
                    lineage_cells[(grp, lin)] += n_lin
                    lineage_donors[(grp, lin)] += 1
                    if lin == "cd8":
                        donor_cd8_id = f"gse231794_donor_{donor_id}_cd8"
                        profiles[donor_cd8_id] = BaselineProfile(
                            baseline_id=donor_cd8_id,
                            title=(
                                f"{grp_label} Donor {donor_id.upper()} CD8+ T Cells (GSE231794)"
                            ),
                            source_gse="GSE231794",
                            tissue_context=f"{grp}_donor_pbmc_cd8",
                            n_cells_or_samples=n_lin,
                            n_donors=1,
                            raw_counts=donor_lin_counts,
                        )
                donor_cell_counts[donor_id] = counts_row

    for grp in ("pv", "hc"):
        grp_label = "Progressive Vitiligo" if grp == "pv" else "Healthy Control"
        donor_span = "PV1-PV5" if grp == "pv" else "HC1-HC3"
        for lin in IMMUNOME_LINEAGES:
            bid = f"gse231794_{grp}_lineage_{lin}"
            profiles[bid] = BaselineProfile(
                baseline_id=bid,
                title=f"{grp_label} {IMMUNOME_LINEAGE_LABELS[lin]} (GSE231794, {donor_span})",
                source_gse="GSE231794",
                tissue_context=f"{grp}_pbmc_lineage_{lin}",
                n_cells_or_samples=lineage_cells[(grp, lin)],
                n_donors=lineage_donors[(grp, lin)],
                raw_counts=lineage_buckets[(grp, lin)],
            )

    return profiles, donor_cell_counts


def load_immunome_baselines(
    cache_path: Path = DEFAULT_IMMUNOME_BASELINES_CACHE,
    gse231794_tar: Path = DEFAULT_GSE231794_TAR,
    force_rebuild: bool = False,
) -> tuple[dict[str, BaselineProfile], dict[str, dict[str, int]]]:
    """Load or build the 28 Phase B GSE231794 immunome baselines with persistent JSON caching."""
    expected_ids = [
        f"gse231794_{grp}_lineage_{lin}" for grp in ("pv", "hc") for lin in IMMUNOME_LINEAGES
    ] + [
        f"gse231794_donor_{donor}_{comp}"
        for donor in GSE231794_ALL_DONORS
        for comp in ("pbmc", "cd8")
    ]
    if cache_path.is_file() and not force_rebuild:
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
        cached_profiles = payload.get("profiles", {})
        cached_counts = payload.get("donor_cell_counts", {})
        if all(bid in cached_profiles for bid in expected_ids) and all(
            d in cached_counts for d in GSE231794_ALL_DONORS
        ):
            return (
                {k: BaselineProfile.from_dict(v) for k, v in cached_profiles.items()},
                {
                    str(d): {str(k): int(v) for k, v in row.items()}
                    for d, row in cached_counts.items()
                },
            )

    profiles, donor_cell_counts = load_gse231794_immunome_profiles(gse231794_tar)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(
        json.dumps(
            {
                "profiles": {k: v.to_dict() for k, v in profiles.items()},
                "donor_cell_counts": donor_cell_counts,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    logger.info("Cached %d immunome baseline profiles to %s", len(profiles), cache_path)
    return profiles, donor_cell_counts
