"""Pre-registered Mitf-ISG, vitiligo skin niche, UVB mobilization, and hairless-skin validation (Seal #21).

Implements ``PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1`` (cryptographically sealed in
``forecasts/mitf-niche-uvb-vitiligo-preregistration.sha256`` before downloading or
inspecting any expression value) across four untouched RNA-seq cohorts (38 samples):

- **Arm M (`GSE102271`, `n = 6`):** FACS-sorted mouse hair-follicle McSCs (`3 WT` vs
  `3 Mitf^{mi-vga9/+}`; `htseq-count`). Tests reverse causal arrow (`Mitf` loss ->
  innate `ISG_INNATE_12` derepression), `Pde4b`/`Itga6` specificity, and `S1pr1`
  9th negative-control check.
- **Arm D (`GSE180647`, `n = 9`):** FACS-sorted melanoma-associated vitiligo skin
  `CD8+` T_RM (`n = 3`), `CD11c+CD11b-` DCs (`n = 3`), and `CD11c+CD11b+`
  monocytes/DCs (`n = 3`; `TPM`). Tests cellular division of labor: unmodified sealed
  `S_TRM` (`2c102804`) + `Cxcr6` in `CD8+` vs `Il1b` + `Cxcl16` in `CD11c+` myeloid cells.
- **Arm U (`GSE247532`, `n = 16`):** 3x UVB-irradiated (`4F + 4M`) vs untreated control
  (`4F + 4M`) telogen dorsal skin (`STAR ReadsPerGene` reverse-stranded counts). Tests
  UVB mobilization of locked `MCSC_CORE`/`MEL_DIFF`, sexual dimorphism, and whole-skin
  `S1pr1` constancy (10th negative-control context).
- **Arm V (`GSE302067`, `n = 7`):** Hairless `hk14SCF/HRM` skin retaining interfollicular
  epidermal melanocytes (`4` untreated control vs `3` vitiligo at weeks 7-12; SRA-verified
  `PR4188` TPM columns in `.xlsx` Sheet 1). Tests cross-species `MEL_DIFF`/`IFN_JAK`
  conservation, Outcome 2/3 mechanism targets, and `S1pr1` (11th context).
"""

from __future__ import annotations

import gzip
import hashlib
import math
import re
import statistics
import tarfile
import xml.etree.ElementTree as ET
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from scipy.stats import mannwhitneyu, wilcoxon

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.lineage_blister_trm import MOUSE_TO_HUMAN_STRM
from vitiligo.models.trm_score import compute_trm_score

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = DEFAULT_ROOT / "docs/repigmentation/mitf-niche-uvb-vitiligo-preregistration.md"
DEFAULT_PREREG_SEAL = DEFAULT_ROOT / "forecasts/mitf-niche-uvb-vitiligo-preregistration.sha256"
DEFAULT_OUTPUT_JSON = (
    DEFAULT_ROOT / "docs/repigmentation/data/mitf-niche-uvb-vitiligo-validation.json"
)

# Locked modules (uppercase mouse symbols; canonical slot -> tuple of accepted symbols)
MCSC_CORE_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = tuple((g, (g,)) for g in MCSC_CORE_GENES)
MEL_DIFF_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = tuple((g, (g,)) for g in MEL_DIFF_GENES)
IFN_JAK_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("STAT1", ("STAT1",)),
    ("IRF1", ("IRF1",)),
    ("CXCL9", ("CXCL9",)),
    ("CXCL10", ("CXCL10",)),
    ("CXCL11", ("CXCL11",)),
    ("GBP1", ("GBP1", "GBP2B")),
    ("GBP2", ("GBP2",)),
    ("IDO1", ("IDO1",)),
    ("TAP1", ("TAP1",)),
    ("B2M", ("B2M",)),
    ("PSMB8", ("PSMB8",)),
    ("PSMB9", ("PSMB9",)),
    ("WARS1", ("WARS1", "WARS")),
    ("SOCS1", ("SOCS1",)),
    ("CD274", ("CD274",)),
    ("JAK2", ("JAK2",)),
)
ISG_INNATE_12: tuple[str, ...] = (
    "IFIT1",
    "IFIT3",
    "ISG15",
    "IRF7",
    "STAT1",
    "STAT2",
    "OASL2",
    "USP18",
    "MX1",
    "BST2",
    "TAP1",
    "B2M",
)
ISG_INNATE_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = tuple((g, (g,)) for g in ISG_INNATE_12)

MYELOID_NICHE_5: tuple[str, ...] = ("IL1B", "CXCL16", "IL15", "IL15RA", "CXCL9")
MECHANISM_TARGETS: tuple[str, ...] = (
    "PDE4B",
    "ITGA6",
    "LAMC2",
    "LAMB3",
    "IL1B",
    "IL15",
    "IL15RA",
    "IL7",
    "IL7R",
    "IL2RB",
    "CD274",
    "S1PR1",
)
ARM_D_AUDIT_GENES: tuple[str, ...] = (
    "IL15",
    "IL15RA",
    "CXCL9",
    "CXCL10",
    "IL7R",
    "IL2RB",
    "PDE4B",
    "S1PR1",
    "CCR7",
    "SELL",
    "IL1B",
    "CXCL16",
    "CXCR6",
    "CD8A",
    "CD8B1",
    "ITGAE",
    "CD69",
    "GZMB",
    "PRF1",
    "IL1RN",
    "NLRP3",
    "NLRP1B",
)

# Official NCBI GEO !Sample_description mapping for GSE180647
GSE180647_SAMPLE_MAP: dict[str, tuple[str, str]] = {
    "JV1": ("GSM5466867", "CD11c+CD11b-"),
    "JV2": ("GSM5466868", "CD11c+CD11b+"),
    "JV3": ("GSM5466869", "CD8+"),
    "JV4": ("GSM5466870", "CD11c+CD11b-"),
    "JV5": ("GSM5466871", "CD11c+CD11b+"),
    "JV6": ("GSM5466872", "CD8+"),
    "JV7": ("GSM5466873", "CD11c+CD11b-"),
    "JV8": ("GSM5466874", "CD11c+CD11b+"),
    "JV9": ("GSM5466875", "CD8+"),
}

# Official NCBI SRA-verified FASTQ -> workbook TPM column mapping for GSE302067
GSE302067_SAMPLE_MAP: dict[str, tuple[str, str, str]] = {
    "PR4188_09_a.TPM": ("GSM9095266", "Control", "ctrl_w0"),
    "PR4188_10_a.TPM": ("GSM9095267", "Control", "ctrl_w0"),
    "PR4188_11_a.TPM": ("GSM9095268", "Control", "ctrl_w0"),
    "PR4188_12_a.TPM": ("GSM9095269", "Control", "ctrl_w0"),
    "PR4188_03_a.TPM": ("GSM9095270", "Vitiligo", "vitiligo_w7"),
    "PR4188_05_a.TPM": ("GSM9095271", "Vitiligo", "vitiligo_w7"),
    "PR4188_06_a.TPM": ("GSM9095272", "Vitiligo", "vitiligo_w12"),
}

_XLSX_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the pre-amendments SHA-256 cryptographic seal of PREREG #21."""
    raw = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed = tokens[0] if tokens else ""
    timestamp = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", raw)
    computed = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if computed != sealed:
        raise ValueError(
            f"Pre-registration seal mismatch for {doc_path}: computed={computed} sealed={sealed}"
        )
    return {
        "prereg_id": "PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1",
        "sealed_sha256": sealed,
        "computed_sha256": computed,
        "sealed_utc": timestamp,
        "verified": True,
    }


def _auroc(pos: list[float], neg: list[float]) -> float:
    """Exact rank-based AUROC P(pos > neg) + 0.5 * P(pos == neg)."""
    if not pos or not neg:
        return math.nan
    wins = 0.0
    for a in pos:
        for b in neg:
            if a > b:
                wins += 1.0
            elif a == b:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def _mwu_summary(
    pos: list[float],
    neg: list[float],
    alternative: str = "greater",
) -> dict[str, float]:
    """Summary stats + Mann-Whitney U test (exact when untied, asymptotic if tied)."""
    mean_pos = statistics.fmean(pos)
    mean_neg = statistics.fmean(neg)
    med_pos = statistics.median(pos)
    med_neg = statistics.median(neg)
    all_vals = pos + neg
    has_ties = len(set(all_vals)) < len(all_vals)
    method = "asymptotic" if has_ties else "exact"
    res = mannwhitneyu(pos, neg, alternative=alternative, method=method)
    return {
        "n_pos": float(len(pos)),
        "n_neg": float(len(neg)),
        "mean_pos": round(mean_pos, 4),
        "mean_neg": round(mean_neg, 4),
        "median_pos": round(med_pos, 4),
        "median_neg": round(med_neg, 4),
        "delta_mean": round(mean_pos - mean_neg, 4),
        "delta_median": round(med_pos - med_neg, 4),
        "auroc": round(_auroc(pos, neg), 4),
        "p_value": float(res.pvalue),
        "u_stat": float(res.statistic),
    }


def _module_score(
    sample_log2: dict[str, float],
    slots: tuple[tuple[str, tuple[str, ...]], ...],
) -> tuple[float, list[str]]:
    """Compute unweighted mean log2 expression across matched canonical module slots."""
    vals: list[float] = []
    matched: list[str] = []
    for canonical, aliases in slots:
        for sym in aliases:
            if sym in sample_log2:
                vals.append(sample_log2[sym])
                matched.append(f"{canonical}:{sym}" if sym != canonical else canonical)
                break
    if not vals:
        return math.nan, []
    return statistics.fmean(vals), matched


def _compute_mouse_strm(sample_linear: dict[str, float]) -> dict[str, Any]:
    """Run unmodified sealed 17-gene S_TRM (2c102804) on linear mouse expression."""
    human_expr: dict[str, float] = {}
    for mouse_sym, human_sym in MOUSE_TO_HUMAN_STRM.items():
        if mouse_sym in sample_linear and human_sym not in human_expr:
            human_expr[human_sym] = float(sample_linear[mouse_sym])
    res = compute_trm_score(human_expr)
    return {
        "s_trm": round(float(res.normalized_score), 4),
        "raw_score": round(float(res.raw_score), 4),
        "log_trm": round(math.log2(1.0 + float(res.trm_core_mean)), 4),
        "log_circ": round(math.log2(1.0 + float(res.circulating_mean)), 4),
        "log_norm": round(math.log2(1.0 + float(res.housekeeping_mean)), 4),
        "detected_core_genes": int(res.detected_core_genes),
        "total_core_genes": int(res.total_core_genes),
    }


def _xlsx_col_letters(cell_ref: str) -> str:
    return "".join(ch for ch in cell_ref if ch.isalpha())


def load_xlsx_sheet1_rows(
    xlsx_path: Path,
    keep_columns: set[str] | None = None,
) -> tuple[list[str], list[dict[str, str]]]:
    """Zero-dependency streaming reader for Sheet 1 of an .xlsx workbook.

    When ``keep_columns`` is provided, only cells whose header name is in
    ``keep_columns`` are extracted into each row dict (substantially faster on
    wide annotation tables while returning identical values).
    """
    with zipfile.ZipFile(xlsx_path) as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            ns = {"m": _XLSX_NS}
            ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in ss_root.findall("m:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))

        headers_by_col: dict[str, str] = {}
        header_order: list[str] = []
        wanted_cols: set[str] = set()
        rows: list[dict[str, str]] = []
        v_tag = f"{{{_XLSX_NS}}}v"
        is_tag = f"{{{_XLSX_NS}}}is"

        with zf.open("xl/worksheets/sheet1.xml") as sf:
            is_first = True
            for _event, elem in ET.iterparse(sf, events=("end",)):
                if not elem.tag.endswith("}row"):
                    continue
                if is_first:
                    for c in elem:
                        col = _xlsx_col_letters(c.attrib.get("r", ""))
                        val = _extract_xlsx_cell(c, shared, v_tag, is_tag)
                        if col and val:
                            headers_by_col[col] = val
                            header_order.append(val)
                            if keep_columns is None or val in keep_columns:
                                wanted_cols.add(col)
                    is_first = False
                    elem.clear()
                    continue

                row: dict[str, str] = {}
                for c in elem:
                    col = _xlsx_col_letters(c.attrib.get("r", ""))
                    if col not in wanted_cols:
                        continue
                    row[headers_by_col[col]] = _extract_xlsx_cell(c, shared, v_tag, is_tag)
                if row:
                    rows.append(row)
                elem.clear()
    return header_order, rows


def _extract_xlsx_cell(
    cell: ET.Element,
    shared: list[str],
    v_tag: str,
    is_tag: str,
) -> str:
    cell_type = cell.attrib.get("t")
    v_el = cell.find(v_tag)
    if cell_type == "s" and v_el is not None and v_el.text is not None:
        return shared[int(v_el.text)]
    if cell_type == "inlineStr":
        is_el = cell.find(is_tag)
        if is_el is not None:
            return "".join(x.text or "" for x in is_el.iter() if x.tag.endswith("}t"))
        return ""
    if v_el is not None and v_el.text is not None:
        return v_el.text
    return ""


def build_mouse_ensembl_symbol_map(
    gse180647_tsv_gz: Path,
    gse302067_xlsx: Path | None = None,
) -> dict[str, str]:
    """Build unversioned ENSMUSG -> uppercase mouse symbol map from deposited GEO annotations."""
    mapping: dict[str, str] = {}
    with gzip.open(gse180647_tsv_gz, "rt", encoding="utf-8", errors="replace") as gz:
        _hdr = gz.readline()
        for line in gz:
            parts = line.rstrip("\n").split("\t", 2)
            if len(parts) >= 2 and parts[0].startswith("ENSMUSG") and parts[1]:
                mapping[parts[0].split(".")[0]] = parts[1].strip().upper()
    if gse302067_xlsx is not None and gse302067_xlsx.exists():
        _hdrs, rows = load_xlsx_sheet1_rows(gse302067_xlsx, keep_columns={"Gene ID", "Gene Name"})
        for row in rows:
            gid = row.get("Gene ID", "").split(".")[0]
            gname = row.get("Gene Name", "").strip().upper()
            if gid.startswith("ENSMUSG") and gname and gid not in mapping:
                mapping[gid] = gname
    return mapping


def load_gse102271_htseq_tar(
    tar_path: Path,
    ens_to_sym: dict[str, str],
) -> dict[str, dict[str, Any]]:
    """Parse GSE102271 htseq-count tar into per-sample linear CPM & log2(1 + CPM)."""
    samples: dict[str, dict[str, Any]] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.name.endswith(".txt.gz"):
                continue
            fobj = tf.extractfile(member)
            if fobj is None:
                continue
            base = Path(member.name).name
            gsm = base.split("_", 1)[0]
            lower = base.lower()
            if "_wt" in lower:
                group = "WT"
            elif "_mitf" in lower:
                group = "Mitf"
            else:
                raise ValueError(f"Unrecognized GSE102271 sample filename: {base}")

            counts_by_sym: dict[str, float] = {}
            total_mapped = 0.0
            n_ens_rows = 0
            with gzip.open(fobj, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2:
                        continue
                    gene_id = parts[0]
                    if not gene_id.startswith("ENSMUSG"):
                        continue
                    val = float(parts[1])
                    total_mapped += val
                    n_ens_rows += 1
                    sym = ens_to_sym.get(gene_id.split(".")[0])
                    if sym:
                        counts_by_sym[sym] = counts_by_sym.get(sym, 0.0) + val

            if total_mapped <= 0:
                raise ValueError(f"Zero mapped reads in {base}")
            scale = 1_000_000.0 / total_mapped
            cpm = {s: c * scale for s, c in counts_by_sym.items()}
            log2_cpm = {s: math.log2(1.0 + v) for s, v in cpm.items()}
            samples[gsm] = {
                "gsm": gsm,
                "filename": base,
                "group": group,
                "total_mapped_counts": round(total_mapped),
                "ensembl_rows": n_ens_rows,
                "cpm": cpm,
                "log2": log2_cpm,
            }
    return samples


def load_gse180647_tpm_tsv(tsv_gz_path: Path) -> dict[str, dict[str, Any]]:
    """Parse GSE180647 featureCounts TPM matrix into per-sample linear TPM & log2(1 + TPM)."""
    with gzip.open(tsv_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        sym_idx = header.index("Gene Name")
        col_indices = {col: header.index(col) for col in GSE180647_SAMPLE_MAP}
        tpm_by_col: dict[str, dict[str, float]] = {col: {} for col in GSE180647_SAMPLE_MAP}
        n_rows = 0
        for line in gz:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= sym_idx:
                continue
            sym = parts[sym_idx].strip().upper()
            if not sym:
                continue
            n_rows += 1
            for col, idx in col_indices.items():
                val = float(parts[idx])
                tpm_by_col[col][sym] = tpm_by_col[col].get(sym, 0.0) + val

    samples: dict[str, dict[str, Any]] = {}
    for col, (gsm, subset) in GSE180647_SAMPLE_MAP.items():
        linear = tpm_by_col[col]
        log2_vals = {s: math.log2(1.0 + v) for s, v in linear.items()}
        samples[col] = {
            "sample_id": col,
            "gsm": gsm,
            "subset": subset,
            "compartment": "CD8+" if subset == "CD8+" else "CD11c+",
            "n_rows": n_rows,
            "tpm": linear,
            "log2": log2_vals,
        }
    return samples


def load_gse247532_star_tar(
    tar_path: Path,
    ens_to_sym: dict[str, str],
) -> dict[str, dict[str, Any]]:
    """Parse GSE247532 STAR ReadsPerGene tar (column 4 reverse-stranded) into CPM & log2(1+CPM)."""
    samples: dict[str, dict[str, Any]] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.name.endswith(".tab.gz"):
                continue
            fobj = tf.extractfile(member)
            if fobj is None:
                continue
            base = Path(member.name).name
            tokens = base.split("_")
            gsm = tokens[0]
            sex_tok = tokens[1].upper()
            trt_tok = tokens[2].lower()
            if sex_tok not in ("F", "M"):
                raise ValueError(f"Unexpected sex token in {base}")
            sex = "Female" if sex_tok == "F" else "Male"
            if trt_tok == "uv":
                treatment = "UVB"
            elif trt_tok == "ctrl":
                treatment = "Ctrl"
            else:
                raise ValueError(f"Unexpected treatment token in {base}")

            counts_by_sym: dict[str, float] = {}
            total_rev = 0.0
            total_sense = 0.0
            n_ens_rows = 0
            with gzip.open(fobj, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    if line.startswith("N_"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 4 or not parts[0].startswith("ENSMUSG"):
                        continue
                    sense_c = float(parts[2])
                    rev_c = float(parts[3])
                    total_sense += sense_c
                    total_rev += rev_c
                    n_ens_rows += 1
                    sym = ens_to_sym.get(parts[0].split(".")[0])
                    if sym:
                        counts_by_sym[sym] = counts_by_sym.get(sym, 0.0) + rev_c

            if total_rev <= 0:
                raise ValueError(f"Zero reverse-stranded reads in {base}")
            scale = 1_000_000.0 / total_rev
            cpm = {s: c * scale for s, c in counts_by_sym.items()}
            log2_cpm = {s: math.log2(1.0 + v) for s, v in cpm.items()}
            rev_frac = total_rev / (total_rev + total_sense)
            samples[gsm] = {
                "gsm": gsm,
                "filename": base,
                "sex": sex,
                "treatment": treatment,
                "total_mapped_counts": round(total_rev),
                "reverse_strand_fraction": round(rev_frac, 4),
                "ensembl_rows": n_ens_rows,
                "cpm": cpm,
                "log2": log2_cpm,
            }
    return samples


def load_gse302067_xlsx(xlsx_path: Path) -> dict[str, dict[str, Any]]:
    """Parse SRA-verified 7 GSE302067 TPM columns from Sheet 1 of the .xlsx workbook."""
    keep = {"Gene ID", "Gene Name", *GSE302067_SAMPLE_MAP.keys()}
    headers, rows = load_xlsx_sheet1_rows(xlsx_path, keep_columns=keep)
    missing_cols = [c for c in GSE302067_SAMPLE_MAP if c not in headers]
    if missing_cols:
        raise ValueError(f"Missing expected GSE302067 TPM columns: {missing_cols}")

    tpm_by_col: dict[str, dict[str, float]] = {c: {} for c in GSE302067_SAMPLE_MAP}
    for row in rows:
        sym = row.get("Gene Name", "").strip().upper()
        if not sym:
            continue
        for col in GSE302067_SAMPLE_MAP:
            raw_v = row.get(col, "")
            val = float(raw_v) if raw_v else 0.0
            tpm_by_col[col][sym] = tpm_by_col[col].get(sym, 0.0) + val

    samples: dict[str, dict[str, Any]] = {}
    for col, (gsm, group, timepoint) in GSE302067_SAMPLE_MAP.items():
        linear = tpm_by_col[col]
        log2_vals = {s: math.log2(1.0 + v) for s, v in linear.items()}
        samples[gsm] = {
            "gsm": gsm,
            "column": col,
            "group": group,
            "timepoint": timepoint,
            "n_rows": len(rows),
            "tpm": linear,
            "log2": log2_vals,
        }
    return samples


def evaluate_gse102271_mitf_mcsc(
    samples: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Arm M: Evaluate Mitf^{mi-vga9/+} (n=3) vs WT (n=3) in FACS-sorted hair-follicle McSCs."""
    mitf_s = [s for s in samples.values() if s["group"] == "Mitf"]
    wt_s = [s for s in samples.values() if s["group"] == "WT"]
    if len(mitf_s) != 3 or len(wt_s) != 3:
        raise ValueError(f"Expected 3 Mitf and 3 WT samples, got {len(mitf_s)} vs {len(wt_s)}")

    # Compute module scores per sample
    def _score_list(
        group: list[dict[str, Any]], slots: tuple[tuple[str, tuple[str, ...]], ...]
    ) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in group]

    isg_mitf = _score_list(mitf_s, ISG_INNATE_SLOTS)
    isg_wt = _score_list(wt_s, ISG_INNATE_SLOTS)
    isg_stats = _mwu_summary(isg_mitf, isg_wt, alternative="greater")

    # Gene-level ISG_INNATE_12 paired Wilcoxon + per-gene table
    isg_gene_rows: list[dict[str, Any]] = []
    mitf_gene_means: list[float] = []
    wt_gene_means: list[float] = []
    n_genes_up = 0
    for g in ISG_INNATE_12:
        mv = [s["log2"].get(g, 0.0) for s in mitf_s]
        wv = [s["log2"].get(g, 0.0) for s in wt_s]
        mm = statistics.fmean(mv)
        wm = statistics.fmean(wv)
        mitf_gene_means.append(mm)
        wt_gene_means.append(wm)
        if mm > wm:
            n_genes_up += 1
        isg_gene_rows.append(
            {
                "gene": g,
                "mitf_mean_log2": round(mm, 4),
                "wt_mean_log2": round(wm, 4),
                "delta_log2": round(mm - wm, 4),
                "auroc": round(_auroc(mv, wv), 4),
            }
        )
    wilcox_res = wilcoxon(mitf_gene_means, wt_gene_means, alternative="greater")
    gene_wilcox_p = float(wilcox_res.pvalue)

    m1_pass = (
        isg_stats["delta_mean"] >= 0.50
        and isg_stats["p_value"] <= 0.05 + 1e-12
        and isg_stats["auroc"] >= 1.0 - 1e-12
        and n_genes_up >= 9
        and gene_wilcox_p < 0.01
    )
    m1_verdict = "MITF_LOSS_DEREPRESSES_MCSC_ISGS" if m1_pass else "MITF_LOSS_NO_ISG_DEREPRESSION"

    # M2: Mitf engagement, MEL_DIFF, MCSC_CORE, IFN_JAK, Pde4b, Itga6, targets
    modules = {
        "ISG_INNATE_12": isg_stats,
        "MEL_DIFF": _mwu_summary(
            _score_list(mitf_s, MEL_DIFF_SLOTS),
            _score_list(wt_s, MEL_DIFF_SLOTS),
            alternative="less",
        ),
        "MCSC_CORE": _mwu_summary(
            _score_list(mitf_s, MCSC_CORE_SLOTS),
            _score_list(wt_s, MCSC_CORE_SLOTS),
            alternative="two-sided",
        ),
        "IFN_JAK_MODULE": _mwu_summary(
            _score_list(mitf_s, IFN_JAK_SLOTS),
            _score_list(wt_s, IFN_JAK_SLOTS),
            alternative="greater",
        ),
    }
    _, ifn_matched = _module_score(mitf_s[0]["log2"], IFN_JAK_SLOTS)

    tracked_genes = ("MITF", "DCT", "TYR", "TYRP1", "PMEL", "MLANA", *MECHANISM_TARGETS)
    gene_audit: dict[str, dict[str, float]] = {}
    for g in tracked_genes:
        mv = [s["log2"].get(g, 0.0) for s in mitf_s]
        wv = [s["log2"].get(g, 0.0) for s in wt_s]
        alt = "greater" if g in ("PDE4B", "ITGA6") else "two-sided"
        gene_audit[g] = _mwu_summary(mv, wv, alternative=alt)

    pde4b = gene_audit["PDE4B"]
    m2_pde4b_verdict = (
        "PDE4B_DOWNSTREAM_OF_MITF_LOSS"
        if (pde4b["delta_mean"] >= 0.75 and pde4b["auroc"] >= 1.0 - 1e-12)
        else "PDE4B_NOT_TRIGGERED_BY_MITF_LOSS_ALONE"
    )

    # M3: S1pr1 9th negative control
    s1pr1 = gene_audit["S1PR1"]
    m3_pass = (
        s1pr1["mean_neg"] < 2.0 and s1pr1["mean_pos"] < 2.0 and abs(s1pr1["delta_mean"]) < 0.50
    )
    m3_verdict = (
        "S1PR1_MCSC_NEGATIVE_CONTROL_PASS" if m3_pass else "S1PR1_MCSC_NEGATIVE_CONTROL_FAIL"
    )

    # Per-sample summary
    per_sample = []
    for s in sorted(samples.values(), key=lambda x: x["gsm"]):
        per_sample.append(
            {
                "gsm": s["gsm"],
                "group": s["group"],
                "total_mapped_counts": s["total_mapped_counts"],
                "isg_innate_12": round(_module_score(s["log2"], ISG_INNATE_SLOTS)[0], 4),
                "mcsc_core": round(_module_score(s["log2"], MCSC_CORE_SLOTS)[0], 4),
                "mel_diff": round(_module_score(s["log2"], MEL_DIFF_SLOTS)[0], 4),
                "mitf_log2": round(s["log2"].get("MITF", 0.0), 4),
                "pde4b_log2": round(s["log2"].get("PDE4B", 0.0), 4),
                "itga6_log2": round(s["log2"].get("ITGA6", 0.0), 4),
                "s1pr1_log2": round(s["log2"].get("S1PR1", 0.0), 4),
            }
        )

    return {
        "accession": "GSE102271",
        "n_samples": len(samples),
        "n_mitf": len(mitf_s),
        "n_wt": len(wt_s),
        "ifn_jak_genes_matched": len(ifn_matched),
        "m1_isg_innate_12": {
            **isg_stats,
            "n_genes_up": n_genes_up,
            "n_genes_total": len(ISG_INNATE_12),
            "gene_wilcoxon_one_sided_p": gene_wilcox_p,
            "per_gene": isg_gene_rows,
            "verdict": m1_verdict,
        },
        "m2_modules": modules,
        "m2_gene_audit": gene_audit,
        "m2_pde4b_verdict": m2_pde4b_verdict,
        "m3_s1pr1": {
            "wt_mean_log2": s1pr1["mean_neg"],
            "mitf_mean_log2": s1pr1["mean_pos"],
            "delta_log2": s1pr1["delta_mean"],
            "verdict": m3_verdict,
        },
        "per_sample": per_sample,
    }


def evaluate_gse180647_skin_niche(
    samples: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Arm D: Evaluate CD8+ T_RM (n=3) vs CD11c+ myeloid subsets (n=6) in vitiligo skin."""
    cd8 = [s for s in samples.values() if s["subset"] == "CD8+"]
    myeloid = [s for s in samples.values() if s["compartment"] == "CD11c+"]
    dc_neg = [s for s in samples.values() if s["subset"] == "CD11c+CD11b-"]
    mono_pos = [s for s in samples.values() if s["subset"] == "CD11c+CD11b+"]
    if len(cd8) != 3 or len(dc_neg) != 3 or len(mono_pos) != 3:
        raise ValueError(
            f"Expected 3/3/3 subsets in GSE180647, got {len(cd8)}/{len(dc_neg)}/{len(mono_pos)}"
        )

    # Sealed 17-gene S_TRM (2c102804) on linear TPM
    strm_by_id: dict[str, dict[str, Any]] = {}
    for sid, s in samples.items():
        strm_by_id[sid] = _compute_mouse_strm(s["tpm"])

    cd8_strm = [strm_by_id[s["sample_id"]]["s_trm"] for s in cd8]
    mye_strm = [strm_by_id[s["sample_id"]]["s_trm"] for s in myeloid]
    dc_strm = [strm_by_id[s["sample_id"]]["s_trm"] for s in dc_neg]
    mono_strm = [strm_by_id[s["sample_id"]]["s_trm"] for s in mono_pos]
    strm_cmp = _mwu_summary(cd8_strm, mye_strm, alternative="greater")

    cd8_cxcr6 = [s["log2"].get("CXCR6", 0.0) for s in cd8]
    mye_cxcr6 = [s["log2"].get("CXCR6", 0.0) for s in myeloid]
    cxcr6_cmp = _mwu_summary(cd8_cxcr6, mye_cxcr6, alternative="greater")

    d1_pass = (
        strm_cmp["auroc"] >= 1.0 - 1e-12
        and strm_cmp["p_value"] <= 0.012
        and strm_cmp["mean_pos"] > 0.20
        and cxcr6_cmp["auroc"] >= 1.0 - 1e-12
        and cxcr6_cmp["delta_mean"] >= 2.0
    )
    d1_verdict = "SKIN_CD8_TRM_COMPARTMENT_CONFIRMED" if d1_pass else "SKIN_CD8_TRM_NOT_SEPARATED"

    # D2: CD11c+ myeloid niche supplies Il1b and Cxcl16
    mye_il1b = [s["log2"].get("IL1B", 0.0) for s in myeloid]
    cd8_il1b = [s["log2"].get("IL1B", 0.0) for s in cd8]
    il1b_cmp = _mwu_summary(mye_il1b, cd8_il1b, alternative="greater")

    mye_cxcl16 = [s["log2"].get("CXCL16", 0.0) for s in myeloid]
    cd8_cxcl16 = [s["log2"].get("CXCL16", 0.0) for s in cd8]
    cxcl16_cmp = _mwu_summary(mye_cxcl16, cd8_cxcl16, alternative="greater")

    d2_pass = (
        il1b_cmp["auroc"] >= 1.0 - 1e-12
        and il1b_cmp["p_value"] <= 0.012
        and il1b_cmp["delta_mean"] >= 2.0
        and cxcl16_cmp["auroc"] >= 1.0 - 1e-12
        and cxcl16_cmp["p_value"] <= 0.012
        and cxcl16_cmp["delta_mean"] >= 2.0
    )
    d2_verdict = (
        "MYELOID_NICHE_IL1B_CXCL16_PROVEN" if d2_pass else "MYELOID_NICHE_LIGANDS_NOT_CONFIRMED"
    )

    # D3: 3-subset & target gene audit
    subset_gene_audit: dict[str, dict[str, Any]] = {}
    for g in ARM_D_AUDIT_GENES:
        v_cd8 = [s["log2"].get(g, 0.0) for s in cd8]
        v_dc = [s["log2"].get(g, 0.0) for s in dc_neg]
        v_mono = [s["log2"].get(g, 0.0) for s in mono_pos]
        v_mye = [s["log2"].get(g, 0.0) for s in myeloid]
        subset_gene_audit[g] = {
            "cd8_mean_log2": round(statistics.fmean(v_cd8), 4),
            "cd11c_cd11b_neg_mean_log2": round(statistics.fmean(v_dc), 4),
            "cd11c_cd11b_pos_mean_log2": round(statistics.fmean(v_mono), 4),
            "pooled_cd11c_mean_log2": round(statistics.fmean(v_mye), 4),
            "delta_myeloid_minus_cd8": round(statistics.fmean(v_mye) - statistics.fmean(v_cd8), 4),
            "delta_cd11bpos_minus_cd11bneg": round(
                statistics.fmean(v_mono) - statistics.fmean(v_dc), 4
            ),
            "auroc_myeloid_vs_cd8": round(_auroc(v_mye, v_cd8), 4),
        }

    myeloid_niche_slots = tuple((g, (g,)) for g in MYELOID_NICHE_5)
    mye_niche_scores = [_module_score(s["log2"], myeloid_niche_slots)[0] for s in myeloid]
    cd8_niche_scores = [_module_score(s["log2"], myeloid_niche_slots)[0] for s in cd8]
    myeloid_niche_5_cmp = _mwu_summary(mye_niche_scores, cd8_niche_scores, alternative="greater")

    per_sample = []
    for sid in sorted(samples.keys(), key=lambda x: int(x.replace("JV", ""))):
        s = samples[sid]
        per_sample.append(
            {
                "sample_id": sid,
                "gsm": s["gsm"],
                "subset": s["subset"],
                **strm_by_id[sid],
                "cxcr6_log2": round(s["log2"].get("CXCR6", 0.0), 4),
                "il1b_log2": round(s["log2"].get("IL1B", 0.0), 4),
                "cxcl16_log2": round(s["log2"].get("CXCL16", 0.0), 4),
                "il15_log2": round(s["log2"].get("IL15", 0.0), 4),
                "il15ra_log2": round(s["log2"].get("IL15RA", 0.0), 4),
                "cxcl9_log2": round(s["log2"].get("CXCL9", 0.0), 4),
                "cxcl10_log2": round(s["log2"].get("CXCL10", 0.0), 4),
                "pde4b_log2": round(s["log2"].get("PDE4B", 0.0), 4),
                "s1pr1_log2": round(s["log2"].get("S1PR1", 0.0), 4),
            }
        )

    return {
        "accession": "GSE180647",
        "n_samples": len(samples),
        "subsets": {"CD8+": 3, "CD11c+CD11b-": 3, "CD11c+CD11b+": 3},
        "d1_cd8_strm": {
            "s_trm_cd8_vs_cd11c": strm_cmp,
            "s_trm_by_subset_mean": {
                "CD8+": round(statistics.fmean(cd8_strm), 4),
                "CD11c+CD11b-": round(statistics.fmean(dc_strm), 4),
                "CD11c+CD11b+": round(statistics.fmean(mono_strm), 4),
            },
            "cxcr6_cd8_vs_cd11c": cxcr6_cmp,
            "verdict": d1_verdict,
        },
        "d2_myeloid_niche": {
            "il1b_cd11c_vs_cd8": il1b_cmp,
            "cxcl16_cd11c_vs_cd8": cxcl16_cmp,
            "myeloid_niche_5_cd11c_vs_cd8": myeloid_niche_5_cmp,
            "verdict": d2_verdict,
        },
        "d3_subset_gene_audit": subset_gene_audit,
        "per_sample": per_sample,
    }


def evaluate_gse247532_uvb_dimorphism(
    samples: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Arm U: Evaluate 3x UVB (n=8) vs Ctrl (n=8) telogen dorsal skin + sexual dimorphism."""
    uvb = [s for s in samples.values() if s["treatment"] == "UVB"]
    ctrl = [s for s in samples.values() if s["treatment"] == "Ctrl"]
    if len(uvb) != 8 or len(ctrl) != 8:
        raise ValueError(f"Expected 8 UVB and 8 Ctrl samples, got {len(uvb)} vs {len(ctrl)}")

    def _scores(
        group: list[dict[str, Any]], slots: tuple[tuple[str, tuple[str, ...]], ...]
    ) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in group]

    mcsc_cmp = _mwu_summary(
        _scores(uvb, MCSC_CORE_SLOTS), _scores(ctrl, MCSC_CORE_SLOTS), alternative="greater"
    )
    mel_cmp = _mwu_summary(
        _scores(uvb, MEL_DIFF_SLOTS), _scores(ctrl, MEL_DIFF_SLOTS), alternative="greater"
    )
    ifn_cmp = _mwu_summary(
        _scores(uvb, IFN_JAK_SLOTS), _scores(ctrl, IFN_JAK_SLOTS), alternative="two-sided"
    )
    isg_cmp = _mwu_summary(
        _scores(uvb, ISG_INNATE_SLOTS), _scores(ctrl, ISG_INNATE_SLOTS), alternative="two-sided"
    )

    strm_uvb = [_compute_mouse_strm(s["cpm"])["s_trm"] for s in uvb]
    strm_ctrl = [_compute_mouse_strm(s["cpm"])["s_trm"] for s in ctrl]
    strm_cmp = _mwu_summary(strm_uvb, strm_ctrl, alternative="two-sided")

    def _passes_u1(stats_dict: dict[str, float]) -> bool:
        return (
            stats_dict["delta_mean"] >= 0.30
            and stats_dict["auroc"] >= 0.85
            and stats_dict["p_value"] < 0.01
        )

    u1_pass = _passes_u1(mcsc_cmp) or _passes_u1(mel_cmp)
    u1_verdict = "UVB_MOBILIZES_MCSC_OR_MELDIFF" if u1_pass else "UVB_NO_BULK_MCSC_SIGNAL"

    # Per-gene UVB vs Ctrl across MCSC_CORE, MEL_DIFF, and MECHANISM_TARGETS
    tracked = (*MCSC_CORE_GENES, *MEL_DIFF_GENES, *MECHANISM_TARGETS)
    seen: set[str] = set()
    gene_audit_all: dict[str, dict[str, float]] = {}
    for g in tracked:
        if g in seen:
            continue
        seen.add(g)
        gene_audit_all[g] = _mwu_summary(
            [s["log2"].get(g, 0.0) for s in uvb],
            [s["log2"].get(g, 0.0) for s in ctrl],
            alternative="two-sided",
        )

    # U2: Sexual dimorphism audit (Male 4v4, Female 4v4, and Male-UVB vs Female-UVB)
    m_uvb = [s for s in uvb if s["sex"] == "Male"]
    m_ctrl = [s for s in ctrl if s["sex"] == "Male"]
    f_uvb = [s for s in uvb if s["sex"] == "Female"]
    f_ctrl = [s for s in ctrl if s["sex"] == "Female"]

    u2_features: dict[str, dict[str, Any]] = {}
    module_specs: list[tuple[str, tuple[tuple[str, tuple[str, ...]], ...]]] = [
        ("MCSC_CORE", MCSC_CORE_SLOTS),
        ("MEL_DIFF", MEL_DIFF_SLOTS),
        ("IFN_JAK_MODULE", IFN_JAK_SLOTS),
        ("ISG_INNATE_12", ISG_INNATE_SLOTS),
    ]
    for name, slots in module_specs:
        mu, mc = _scores(m_uvb, slots), _scores(m_ctrl, slots)
        fu, fc = _scores(f_uvb, slots), _scores(f_ctrl, slots)
        u2_features[name] = {
            "male_uvb_vs_ctrl": _mwu_summary(mu, mc, alternative="two-sided"),
            "female_uvb_vs_ctrl": _mwu_summary(fu, fc, alternative="two-sided"),
            "male_uvb_vs_female_uvb": _mwu_summary(mu, fu, alternative="two-sided"),
        }

    for g in (
        "PDE4B",
        "LAMC2",
        "LAMB3",
        "ITGA6",
        "IL1B",
        "IL15",
        "IL15RA",
        "IL7",
        "IL7R",
        "IL2RB",
        "CD274",
        "S1PR1",
    ):
        mu = [s["log2"].get(g, 0.0) for s in m_uvb]
        mc = [s["log2"].get(g, 0.0) for s in m_ctrl]
        fu = [s["log2"].get(g, 0.0) for s in f_uvb]
        fc = [s["log2"].get(g, 0.0) for s in f_ctrl]
        u2_features[g] = {
            "male_uvb_vs_ctrl": _mwu_summary(mu, mc, alternative="two-sided"),
            "female_uvb_vs_ctrl": _mwu_summary(fu, fc, alternative="two-sided"),
            "male_uvb_vs_female_uvb": _mwu_summary(mu, fu, alternative="two-sided"),
        }

    # U3: S1pr1 whole-skin constancy (10th negative control)
    s1pr1 = gene_audit_all["S1PR1"]
    u3_verdict = (
        "S1PR1_UVB_WHOLE_SKIN_CONSTANT"
        if abs(s1pr1["delta_mean"]) < 0.50
        else "S1PR1_UVB_WHOLE_SKIN_SHIFTED"
    )

    per_sample = []
    for s in sorted(samples.values(), key=lambda x: x["gsm"]):
        per_sample.append(
            {
                "gsm": s["gsm"],
                "sex": s["sex"],
                "treatment": s["treatment"],
                "total_mapped_counts": s["total_mapped_counts"],
                "reverse_strand_fraction": s["reverse_strand_fraction"],
                "mcsc_core": round(_module_score(s["log2"], MCSC_CORE_SLOTS)[0], 4),
                "mel_diff": round(_module_score(s["log2"], MEL_DIFF_SLOTS)[0], 4),
                "ifn_jak_module": round(_module_score(s["log2"], IFN_JAK_SLOTS)[0], 4),
                "s_trm": _compute_mouse_strm(s["cpm"])["s_trm"],
                "s1pr1_log2": round(s["log2"].get("S1PR1", 0.0), 4),
            }
        )

    return {
        "accession": "GSE247532",
        "n_samples": len(samples),
        "n_uvb": len(uvb),
        "n_ctrl": len(ctrl),
        "u1_modules": {
            "MCSC_CORE": mcsc_cmp,
            "MEL_DIFF": mel_cmp,
            "IFN_JAK_MODULE": ifn_cmp,
            "ISG_INNATE_12": isg_cmp,
            "S_TRM": strm_cmp,
            "verdict": u1_verdict,
        },
        "u1_gene_audit": gene_audit_all,
        "u2_sexual_dimorphism": u2_features,
        "u3_s1pr1": {
            "uvb_mean_log2": s1pr1["mean_pos"],
            "ctrl_mean_log2": s1pr1["mean_neg"],
            "delta_log2": s1pr1["delta_mean"],
            "verdict": u3_verdict,
        },
        "per_sample": per_sample,
    }


def evaluate_gse302067_hairless_vitiligo(
    samples: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Arm V: Evaluate hk14SCF/HRM hairless vitiligo (n=3) vs Control (n=4)."""
    vit = [s for s in samples.values() if s["group"] == "Vitiligo"]
    ctrl = [s for s in samples.values() if s["group"] == "Control"]
    if len(vit) != 3 or len(ctrl) != 4:
        raise ValueError(
            f"Expected 3 Vitiligo and 4 Control samples, got {len(vit)} vs {len(ctrl)}"
        )

    def _scores(
        group: list[dict[str, Any]], slots: tuple[tuple[str, tuple[str, ...]], ...]
    ) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in group]

    mel_vit, mel_ctrl = _scores(vit, MEL_DIFF_SLOTS), _scores(ctrl, MEL_DIFF_SLOTS)
    mel_cmp = _mwu_summary(mel_vit, mel_ctrl, alternative="less")
    mel_auroc_depleted = round(_auroc(mel_ctrl, mel_vit), 4)

    ifn_vit, ifn_ctrl = _scores(vit, IFN_JAK_SLOTS), _scores(ctrl, IFN_JAK_SLOTS)
    ifn_cmp = _mwu_summary(ifn_vit, ifn_ctrl, alternative="greater")

    mcsc_cmp = _mwu_summary(
        _scores(vit, MCSC_CORE_SLOTS), _scores(ctrl, MCSC_CORE_SLOTS), alternative="two-sided"
    )
    isg_cmp = _mwu_summary(
        _scores(vit, ISG_INNATE_SLOTS), _scores(ctrl, ISG_INNATE_SLOTS), alternative="greater"
    )

    strm_vit = [_compute_mouse_strm(s["tpm"])["s_trm"] for s in vit]
    strm_ctrl = [_compute_mouse_strm(s["tpm"])["s_trm"] for s in ctrl]
    strm_cmp = _mwu_summary(strm_vit, strm_ctrl, alternative="greater")

    v1_pass = (
        mel_cmp["delta_mean"] <= -1.0
        and mel_auroc_depleted >= 1.0 - 1e-12
        and mel_cmp["p_value"] <= 0.029
        and ifn_cmp["delta_mean"] >= 0.50
        and ifn_cmp["auroc"] >= 1.0 - 1e-12
        and ifn_cmp["p_value"] <= 0.029
    )
    v1_verdict = (
        "HAIRLESS_VITILIGO_CONSERVATION_CONFIRMED" if v1_pass else "HAIRLESS_VITILIGO_DIVERGENT"
    )

    tracked = (
        *MEL_DIFF_GENES,
        *MCSC_CORE_GENES,
        *MECHANISM_TARGETS,
        "CXCL9",
        "CXCL10",
        "IFNG",
        "CD8A",
        "CD8B1",
        "CXCR6",
        "CXCL16",
    )
    seen: set[str] = set()
    gene_audit: dict[str, dict[str, float]] = {}
    for g in tracked:
        if g in seen:
            continue
        seen.add(g)
        gene_audit[g] = _mwu_summary(
            [s["log2"].get(g, 0.0) for s in vit],
            [s["log2"].get(g, 0.0) for s in ctrl],
            alternative="two-sided",
        )

    s1pr1 = gene_audit["S1PR1"]
    v2_s1pr1_verdict = (
        "S1PR1_HAIRLESS_WHOLE_SKIN_CONSTANT"
        if abs(s1pr1["delta_mean"]) < 0.50
        else "S1PR1_HAIRLESS_WHOLE_SKIN_SHIFTED"
    )

    per_sample = []
    for s in sorted(samples.values(), key=lambda x: x["gsm"]):
        strm = _compute_mouse_strm(s["tpm"])
        per_sample.append(
            {
                "gsm": s["gsm"],
                "column": s["column"],
                "group": s["group"],
                "timepoint": s["timepoint"],
                "mel_diff": round(_module_score(s["log2"], MEL_DIFF_SLOTS)[0], 4),
                "mcsc_core": round(_module_score(s["log2"], MCSC_CORE_SLOTS)[0], 4),
                "ifn_jak_module": round(_module_score(s["log2"], IFN_JAK_SLOTS)[0], 4),
                "isg_innate_12": round(_module_score(s["log2"], ISG_INNATE_SLOTS)[0], 4),
                **strm,
                "pde4b_log2": round(s["log2"].get("PDE4B", 0.0), 4),
                "lamc2_log2": round(s["log2"].get("LAMC2", 0.0), 4),
                "itga6_log2": round(s["log2"].get("ITGA6", 0.0), 4),
                "il1b_log2": round(s["log2"].get("IL1B", 0.0), 4),
                "il15ra_log2": round(s["log2"].get("IL15RA", 0.0), 4),
                "il7r_log2": round(s["log2"].get("IL7R", 0.0), 4),
                "s1pr1_log2": round(s["log2"].get("S1PR1", 0.0), 4),
            }
        )

    return {
        "accession": "GSE302067",
        "n_samples": len(samples),
        "n_vitiligo": len(vit),
        "n_control": len(ctrl),
        "v1_conservation": {
            "MEL_DIFF": {**mel_cmp, "auroc_depleted": mel_auroc_depleted},
            "IFN_JAK_MODULE": ifn_cmp,
            "MCSC_CORE": mcsc_cmp,
            "ISG_INNATE_12": isg_cmp,
            "S_TRM": strm_cmp,
            "verdict": v1_verdict,
        },
        "v2_gene_audit": gene_audit,
        "v2_s1pr1": {
            "vitiligo_mean_log2": s1pr1["mean_pos"],
            "control_mean_log2": s1pr1["mean_neg"],
            "delta_log2": s1pr1["delta_mean"],
            "verdict": v2_s1pr1_verdict,
        },
        "per_sample": per_sample,
    }


def run_mitf_niche_uvb_vitiligo_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify Seal #21 and execute all four pre-registered RNA-seq validation arms."""
    seal = verify_prereg_seal(doc_path=doc_path, seal_path=seal_path)

    gse102271_tar = geo_dir / "GSE102271" / "GSE102271_RAW.tar"
    gse180647_tsv = geo_dir / "GSE180647" / "GSE180647_featurecounts.readcounts_tpm.ann.tsv.gz"
    gse247532_tar = geo_dir / "GSE247532" / "GSE247532_RAW.tar"
    gse302067_xlsx = geo_dir / "GSE302067" / "GSE302067_PR4188_gene_expression.xlsx"

    ens_to_sym = build_mouse_ensembl_symbol_map(
        gse180647_tsv_gz=gse180647_tsv,
        gse302067_xlsx=gse302067_xlsx,
    )

    arm_m = evaluate_gse102271_mitf_mcsc(load_gse102271_htseq_tar(gse102271_tar, ens_to_sym))
    arm_d = evaluate_gse180647_skin_niche(load_gse180647_tpm_tsv(gse180647_tsv))
    arm_u = evaluate_gse247532_uvb_dimorphism(load_gse247532_star_tar(gse247532_tar, ens_to_sym))
    arm_v = evaluate_gse302067_hairless_vitiligo(load_gse302067_xlsx(gse302067_xlsx))

    return {
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "ensembl_annotation_count": len(ens_to_sym),
        "total_samples": (
            arm_m["n_samples"] + arm_d["n_samples"] + arm_u["n_samples"] + arm_v["n_samples"]
        ),
        "decision": {
            "M1_mitf_isg": arm_m["m1_isg_innate_12"]["verdict"],
            "M2_mitf_pde4b": arm_m["m2_pde4b_verdict"],
            "M3_s1pr1_context9": arm_m["m3_s1pr1"]["verdict"],
            "D1_cd8_strm": arm_d["d1_cd8_strm"]["verdict"],
            "D2_myeloid_niche": arm_d["d2_myeloid_niche"]["verdict"],
            "U1_uvb_mcsc": arm_u["u1_modules"]["verdict"],
            "U3_s1pr1_context10": arm_u["u3_s1pr1"]["verdict"],
            "V1_hairless_vitiligo": arm_v["v1_conservation"]["verdict"],
            "V2_s1pr1_context11": arm_v["v2_s1pr1"]["verdict"],
        },
        "arm_m_gse102271": arm_m,
        "arm_d_gse180647": arm_d,
        "arm_u_gse247532": arm_u,
        "arm_v_gse302067": arm_v,
    }
