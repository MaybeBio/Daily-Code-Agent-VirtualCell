"""
Stage 3B (Revised): Human Genetic Triangulation — LD-Aware Drug-Target cis-MR & Colocalization
Evaluates all 18 prespecified pharmacological targets and CellGemma-reversed effectors
(including PKM, SV2A, GABRA1, CYP11B1, HMGCR, ITGAL, ITGAM, S100A8/A9/A12, IL10RA, CD74,
CLU, ENO1, BSG, TGFBR2, SLC16A3, MT2A) against FinnGen R12 (n = 500,348):
  - Positive Control: Statin Medication (RX_STATIN: 183,578 cases / 316,770 ctrls)
  - Primary Renal Outcome 1: Acute Kidney Injury / Acute Renal Failure (N14_ACUTERENFAIL: 8,383 / 480,448)
  - Primary Renal Outcome 2: Dialysis / RRT (N14_DIALYSIS: 1,432 / 480,448)
  - Systemic Sepsis Outcome: Bacterial Septicaemia / Sepsis (AB1_OTHER_SEPSIS: 17,133 / 439,048)

Methodological Upgrades (Peer-Review Remediation Step 2):
  1. Strict Biological Tissue Whitelist: restricts GTEx v10 cis-eQTL instruments strictly to
     biologically relevant vascular, immune, renal, CNS, adrenal, hepatic, or skeletal-muscle
     tissues (eliminating non-target tissues such as Vagina, Skin, and Cultured Fibroblasts).
  2. True 1000 Genomes Phase 3 EUR LD Clumping (r^2 < 0.10 within +/-500 kb) via cached Ensembl
     REST LD queries, reporting BOTH LD-free Lead-Instrument Wald Ratio (primary) and
     1000G-EUR LD-clumped IVW (secondary, with max pairwise r^2 audit and Cochran's Q).
  3. Unambiguous Dual Effect Orientation: explicitly exports BOTH standardized (+1 SD higher
     gene expression) OR/95% CI AND drug-action-mimicking (-1 SD inhibition or +1 SD activation)
     OR/95% CI, plus Benjamini-Hochberg FDR across all 54 disease tests.
  4. Multi-Tissue Sensitivity Sheet for key drug targets (SV2A, GABRA1, PKM, ENO1).
"""

from __future__ import annotations

import gzip
import io
import json
import os
import struct
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import special, stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "04_transcriptomics_mr" / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CACHE_DIR = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "cis_mr_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Strict biologically relevant tissue whitelist (ZERO Skin / Vagina / Fibroblasts / Esophagus / Nerve)
BIOLOGICAL_ALLOWED_TISSUES = {
    "Kidney_Cortex",
    "Whole_Blood",
    "Artery_Tibial",
    "Artery_Aorta",
    "Artery_Coronary",
    "Spleen",
    "Lung",
    "Adrenal_Gland",
    "Liver",
    "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Caudate_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Muscle_Skeletal",
}

# (gene_symbol, mechanism_role, drug_action_dir (-1 = inhibition, +1 = activation), ordered_preferred_tissues)
TARGET_PANEL: list[tuple[str, str, int, list[str]]] = [
    ("SV2A", "Levetiracetam primary target (Dual-Axis #1 leader)", -1, ["Artery_Tibial", "Artery_Aorta", "Brain_Hippocampus", "Spleen", "Lung"]),
    ("GABRA1", "Propofol primary GABA-A alpha-1 target (Systemic MS1+ / Renal- sedative)", +1, ["Brain_Caudate_basal_ganglia", "Brain_Frontal_Cortex_BA9", "Brain_Putamen_basal_ganglia"]),
    ("CYP11B1", "Etomidate off-target adrenal 11-beta-hydroxylase inhibition", -1, ["Adrenal_Gland", "Liver", "Whole_Blood"]),
    ("HMGCR", "Canonical statin primary target (Single-Axis falsification control)", -1, ["Muscle_Skeletal", "Whole_Blood", "Liver", "Spleen"]),
    ("ITGAL", "Simvastatin-specific direct allosteric target (LFA-1 I-domain)", -1, ["Whole_Blood", "Artery_Tibial", "Lung"]),
    ("ITGAM", "CellGemma-suppressed leukocyte Mac-1 integrin", -1, ["Artery_Aorta", "Artery_Coronary", "Whole_Blood", "Spleen"]),
    ("S100A9", "CellGemma-suppressed Sepsis MS1 alarmin", -1, ["Whole_Blood", "Artery_Aorta", "Lung"]),
    ("S100A8", "CellGemma-suppressed Sepsis MS1 alarmin", -1, ["Whole_Blood", "Lung", "Artery_Tibial"]),
    ("S100A12", "CellGemma-suppressed Sepsis MS1 alarmin", -1, ["Whole_Blood", "Spleen", "Lung"]),
    ("IL10RA", "CellGemma-upregulated monocyte anti-inflammatory receptor", +1, ["Artery_Tibial", "Whole_Blood", "Spleen"]),
    ("CD74", "CellGemma-restored MHC-II antigen presentation invariant chain", +1, ["Whole_Blood", "Spleen", "Kidney_Cortex", "Adrenal_Gland"]),
    ("CLU", "CellGemma-suppressed MS1 clusterin", -1, ["Artery_Aorta", "Artery_Tibial", "Spleen", "Lung"]),
    ("PKM", "CellGemma-suppressed AKI proximal tubule glycolytic switch", -1, ["Artery_Aorta", "Whole_Blood", "Muscle_Skeletal", "Spleen"]),
    ("ENO1", "CellGemma-suppressed AKI proximal tubule glycolytic enzyme", -1, ["Artery_Tibial", "Artery_Aorta", "Lung", "Muscle_Skeletal"]),
    ("BSG", "CellGemma-suppressed renal endothelial CD147/EMMPRIN", -1, ["Whole_Blood", "Artery_Aorta", "Artery_Tibial", "Lung"]),
    ("TGFBR2", "CellGemma-suppressed renal endothelial TGF-beta receptor II", -1, ["Artery_Tibial", "Artery_Aorta", "Muscle_Skeletal"]),
    ("SLC16A3", "CellGemma-suppressed endothelial MCT4 lactate transporter", -1, ["Whole_Blood", "Spleen", "Artery_Tibial", "Lung"]),
    ("MT2A", "CellGemma-induced renal endothelial metallothionein shield", +1, ["Whole_Blood", "Artery_Aorta", "Artery_Tibial", "Muscle_Skeletal"]),
]

MULTI_TISSUE_SENSITIVITY_SPECS: list[tuple[str, list[str]]] = [
    ("SV2A", ["Artery_Tibial", "Artery_Aorta", "Brain_Hippocampus", "Spleen"]),
    ("GABRA1", ["Brain_Caudate_basal_ganglia", "Brain_Frontal_Cortex_BA9"]),
    ("PKM", ["Artery_Aorta", "Whole_Blood", "Muscle_Skeletal"]),
    ("ENO1", ["Artery_Tibial", "Artery_Aorta", "Lung"]),
]

FINNGEN_OUTCOMES = {
    "RX_STATIN": (
        "Statin Medication (Positive Control)",
        183578,
        316770,
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_RX_STATIN.gz",
    ),
    "N14_ACUTERENFAIL": (
        "Acute Kidney Injury / Acute Renal Failure",
        8383,
        480448,
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_ACUTERENFAIL.gz",
    ),
    "N14_DIALYSIS": (
        "Renal Replacement Therapy / Dialysis",
        1432,
        480448,
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_DIALYSIS.gz",
    ),
    "AB1_OTHER_SEPSIS": (
        "Systemic Bacterial Sepsis / Septicaemia",
        17133,
        439048,
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_AB1_OTHER_SEPSIS.gz",
    ),
}


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([])
    order = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    ranked[order] = np.arange(1, n + 1)
    q = pvals * n / ranked
    q_sorted = np.minimum.accumulate(q[order][::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q_sorted, 0.0, 1.0)
    return out


def fetch_gtex_gene_info_and_eqtls(gene: str) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    id_file = CACHE_DIR / f"gtex_id_{gene}.json"
    eq_file = CACHE_DIR / f"gtex_eqtls_{gene}.json"
    if not id_file.exists() or not eq_file.exists():
        gtex_cli = os.environ.get("GTEX_CLI_PATH", "")
        if not gtex_cli:
            raise FileNotFoundError(f"Cached GTEx JSON missing for {gene} and GTEX_CLI_PATH not set.")
        if not id_file.exists():
            subprocess.run(["uv", "run", gtex_cli, "resolve-gencode-id", gene, "--output", str(id_file)], check=True)
        ginfo_tmp = json.loads(id_file.read_text(encoding="utf-8"))
        gid = (ginfo_tmp[0] if isinstance(ginfo_tmp, list) else ginfo_tmp)["gencode_id"]
        if not eq_file.exists():
            subprocess.run(["uv", "run", gtex_cli, "get-gene-eqtls", gid, "--output", str(eq_file)], check=True)
    ginfo = json.loads(id_file.read_text(encoding="utf-8"))
    if isinstance(ginfo, list):
        ginfo = ginfo[0]
    eqtls = json.loads(eq_file.read_text(encoding="utf-8"))
    return ginfo, eqtls if isinstance(eqtls, list) else []


def parse_tbi_linear_index(pheno: str, gz_url: str) -> dict[str, list[int]]:
    tbi_file = CACHE_DIR / f"{pheno}.gz.tbi"
    if not tbi_file.exists():
        r = requests.get(gz_url + ".tbi", timeout=30)
        r.raise_for_status()
        tbi_file.write_bytes(r.content)
    raw = gzip.decompress(tbi_file.read_bytes())
    buf = io.BytesIO(raw)
    _magic, _n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack("<4siiiiiiii", buf.read(36))
    names = [s.decode("ascii") for s in buf.read(l_nm).split(b"\x00") if s]
    lin: dict[str, list[int]] = {}
    for name in names:
        n_bin = struct.unpack("<i", buf.read(4))[0]
        for _ in range(n_bin):
            _bid, n_chunk = struct.unpack("<Ii", buf.read(8))
            buf.seek(n_chunk * 16, io.SEEK_CUR)
        n_intv = struct.unpack("<i", buf.read(4))[0]
        ioffs = list(struct.unpack(f"<{n_intv}Q", buf.read(8 * n_intv))) if n_intv > 0 else []
        lin[name] = ioffs
    return lin


def decompress_bgzf_stream(data: bytes) -> str:
    out = bytearray()
    pos = 0
    n = len(data)
    while pos + 18 <= n:
        if data[pos : pos + 4] != b"\x1f\x8b\x08\x04":
            break
        xlen = struct.unpack("<H", data[pos + 10 : pos + 12])[0]
        bsize = None
        epos = pos + 12
        while epos < pos + 12 + xlen:
            si1, si2, slen = struct.unpack("<BBH", data[epos : epos + 4])
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack("<H", data[epos + 4 : epos + 6])[0] + 1
            epos += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        out.extend(gzip.decompress(data[pos : pos + bsize]))
        pos += bsize
    return out.decode("utf-8", errors="replace")


def slice_finngen_locus(
    pheno: str,
    gz_url: str,
    lin_idx: dict[str, list[int]],
    chrom_clean: str,
    start_bp: int,
    end_bp: int,
) -> pd.DataFrame:
    cache_pq = CACHE_DIR / f"fg_{pheno}_chr{chrom_clean}_{start_bp}_{end_bp}.parquet"
    if cache_pq.exists():
        return pd.read_parquet(cache_pq)

    chrom_key = chrom_clean if chrom_clean in lin_idx else f"chr{chrom_clean}"
    ioffs = lin_idx[chrom_key]
    w_s = max(0, (start_bp >> 14) - 1)
    w_e = min(len(ioffs) - 1, (end_bp >> 14) + 3)

    s_voff = 0
    for idx in range(w_s, -1, -1):
        if ioffs[idx] > 0:
            s_voff = ioffs[idx]
            break
    if s_voff == 0:
        s_voff = next((v for v in ioffs[w_s:] if v > 0), 0)
    e_voff = max(ioffs[w_s : min(len(ioffs), w_e + 4)])
    s_byte = s_voff >> 16
    e_byte = (e_voff >> 16) + 131072

    resp = requests.get(gz_url, headers={"Range": f"bytes={s_byte}-{e_byte}"}, timeout=35)
    resp.raise_for_status()
    txt = decompress_bgzf_stream(resp.content)
    rows = []
    for ln in txt.splitlines():
        if not ln or ln.startswith("#"):
            continue
        ps = ln.split("\t")
        if len(ps) < 11 or ps[0] != chrom_key:
            continue
        try:
            pos = int(ps[1])
            if start_bp <= pos <= end_bp:
                rows.append((
                    pos,
                    ps[2].upper(),
                    ps[3].upper(),
                    ps[4],
                    float(ps[6]),
                    float(ps[8]),
                    float(ps[9]),
                    float(ps[10]),
                ))
        except ValueError:
            continue
    df = pd.DataFrame(rows, columns=["pos", "ref", "alt", "rsid", "pval", "beta", "se", "af_alt"])
    df.to_parquet(cache_pq, index=False)
    return df


def is_ambiguous_palindromic(ref: str, alt: str, af: float) -> bool:
    pair = {ref, alt}
    return pair in ({"A", "T"}, {"C", "G"}) and (0.42 <= af <= 0.58)


def clean_rsid(raw_rsid: str) -> str:
    """Extracts the primary rsID when FinnGen lists comma-separated rsIDs."""
    for tok in str(raw_rsid).split(","):
        t = tok.strip()
        if t.startswith("rs") and t[2:].isdigit():
            return t
    return str(raw_rsid).split(",")[0].strip()


def fetch_1000g_eur_ld_neighbors(rsid: str, r2_min: float = 0.05) -> tuple[bool, dict[str, float]]:
    """
    Queries Ensembl REST API for 1000 Genomes Phase 3 EUR LD neighbors within +/-500 kb.
    Returns (in_1000g_eur_flag, {neighbor_rsid: r2}).
    Results are cached locally on SSD for full reproducibility.
    """
    rs = clean_rsid(rsid)
    if not rs.startswith("rs"):
        return False, {}
    ld_cache = CACHE_DIR / f"ld_eur_{rs}.json"
    if ld_cache.exists():
        payload = json.loads(ld_cache.read_text(encoding="utf-8"))
        return bool(payload.get("ok", False)), {k: float(v) for k, v in payload.get("r2_map", {}).items()}

    url = f"https://rest.ensembl.org/ld/human/{rs}/1000GENOMES:phase_3:EUR?r2={r2_min};window_size=500"
    for attempt in range(3):
        try:
            resp = requests.get(url, headers={"Content-Type": "application/json"}, timeout=20)
            if resp.status_code == 200:
                arr = resp.json()
                r2_map: dict[str, float] = {rs: 1.0}
                for item in arr:
                    v2 = item.get("variation2")
                    r2_val = item.get("r2")
                    if v2 and r2_val is not None:
                        r2_map[str(v2)] = float(r2_val)
                ld_cache.write_text(json.dumps({"ok": True, "r2_map": r2_map}), encoding="utf-8")
                time.sleep(0.12)
                return True, r2_map
            if resp.status_code == 429:
                time.sleep(1.5 * (attempt + 1))
                continue
            # 400 = variant not present in 1000G EUR reference panel
            ld_cache.write_text(json.dumps({"ok": False, "r2_map": {}, "status": resp.status_code}), encoding="utf-8")
            time.sleep(0.12)
            return False, {}
        except requests.RequestException:
            time.sleep(1.0 * (attempt + 1))
    return False, {}


def coloc_abf(beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray) -> float:
    if len(beta1) < 3:
        return np.nan
    w1, w2 = 0.15 ** 2, 0.20 ** 2
    v1, v2 = se1 ** 2, se2 ** 2
    r1 = w1 / (v1 + w1)
    r2 = w2 / (v2 + w2)
    z1 = beta1 / np.maximum(se1, 1e-12)
    z2 = beta2 / np.maximum(se2, 1e-12)
    lABF1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    lABF2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))

    p1, p2, p12 = 1e-4, 1e-4, 1e-5
    lH0 = 0.0
    lH1 = np.log(p1) + special.logsumexp(lABF1)
    lH2 = np.log(p2) + special.logsumexp(lABF2)
    sum1 = special.logsumexp(lABF1)
    sum2 = special.logsumexp(lABF2)
    same_sum = special.logsumexp(lABF1 + lABF2)
    diff_arg = (sum1 + sum2) - same_sum
    if diff_arg > 0:
        lH3 = np.log(p1) + np.log(p2) + same_sum + np.log(np.expm1(diff_arg))
    else:
        lH3 = -1e9
    lH4 = np.log(p12) + same_sum
    denom = special.logsumexp([lH0, lH1, lH2, lH3, lH4])
    return float(np.exp(lH4 - denom))


def run_ld_aware_clumping_once(
    df_ref: pd.DataFrame, r2_thresh: float = 0.10, max_snps: int = 5
) -> tuple[str, list[str], bool, float]:
    """
    Performs greedy 1000G Phase 3 EUR LD clumping (r^2 < 0.10 within +/-500 kb) ONCE per (gene, tissue).
    Secondary SNPs are admitted ONLY if biallelic, MAF >= 0.01, polymorphic in 1000G EUR
    (len(r2_map) >= 2), and pairwise r^2 < r2_thresh with all previously accepted SNPs.
    Caps multi-SNP cis-IVW at `max_snps` highest-F independent instruments.
    Returns (lead_rsid, clumped_rsids, ld_verified, max_pairwise_r2).
    """
    strong = df_ref[df_ref["F_stat"] >= 10.0].sort_values("F_stat", ascending=False).reset_index(drop=True)
    lead_rs = clean_rsid(str(strong.iloc[0]["rsid"]))
    lead_ok, lead_map = fetch_1000g_eur_ld_neighbors(lead_rs)
    lead_verified = bool(lead_ok and len(lead_map) >= 2)

    accepted: list[tuple[str, dict[str, float]]] = [(lead_rs, lead_map)]
    max_pair_r2 = 0.0
    api_checks = 0

    if lead_verified:
        for _, row in strong.iloc[1:].iterrows():
            if len(accepted) >= max_snps or api_checks >= 12:
                break
            if not bool(row.get("is_common_biallelic", True)):
                continue
            rs_cand = clean_rsid(str(row["rsid"]))
            if any(rs_cand == prev_rs for prev_rs, _ in accepted):
                continue

            is_indep = True
            pair_r2_this = 0.0
            for _prev_rs, prev_map in accepted:
                r2_val = prev_map.get(rs_cand, 0.0)
                if r2_val >= r2_thresh:
                    is_indep = False
                    break
                pair_r2_this = max(pair_r2_this, r2_val)
            if not is_indep:
                continue

            api_checks += 1
            cand_ok, cand_map = fetch_1000g_eur_ld_neighbors(rs_cand)
            if not (cand_ok and len(cand_map) >= 2):
                continue
            for prev_rs, _ in accepted:
                r2_sym = cand_map.get(prev_rs, 0.0)
                if r2_sym >= r2_thresh:
                    is_indep = False
                    break
                pair_r2_this = max(pair_r2_this, r2_sym)
            if is_indep:
                max_pair_r2 = max(max_pair_r2, pair_r2_this)
                accepted.append((rs_cand, cand_map))

    clumped_rsids = [x[0] for x in accepted]
    return lead_rs, clumped_rsids, lead_verified, round(float(max_pair_r2), 4)


def run_mr_from_clumped(
    df_h: pd.DataFrame,
    lead_rsid: str,
    clumped_rsids: list[str],
    ld_verified: bool,
    max_pair_r2: float,
) -> dict[str, Any]:
    df_h = df_h.copy()
    df_h["clean_rsid"] = df_h["rsid"].map(clean_rsid)
    lead_sub = df_h[df_h["clean_rsid"] == lead_rsid]
    lead = lead_sub.iloc[0] if not lead_sub.empty else df_h.sort_values("F_stat", ascending=False).iloc[0]

    b_wr = float(lead["beta_out"] / lead["beta_exp"])
    se_wr = float(
        np.sqrt(
            (lead["se_out"] ** 2) / (lead["beta_exp"] ** 2)
            + (lead["beta_out"] ** 2) * (lead["se_exp"] ** 2) / (lead["beta_exp"] ** 4)
        )
    )
    p_wr = float(2.0 * stats.norm.sf(abs(b_wr / max(se_wr, 1e-12))))

    clumped = df_h[df_h["clean_rsid"].isin(clumped_rsids)].drop_duplicates(subset=["clean_rsid"])
    if len(clumped) >= 2:
        bx = clumped["beta_exp"].to_numpy(dtype=float)
        by = clumped["beta_out"].to_numpy(dtype=float)
        sy = clumped["se_out"].to_numpy(dtype=float)
        ratios = by / bx
        weights = (bx ** 2) / (sy ** 2)
        b_ivw = float(np.sum(weights * ratios) / np.sum(weights))
        q_stat = float(np.sum(weights * ((ratios - b_ivw) ** 2)))
        df_q = len(clumped) - 1
        q_pval = float(stats.chi2.sf(q_stat, df_q))
        phi = max(1.0, q_stat / df_q)
        se_ivw = float(np.sqrt(phi / np.sum(weights)))
        p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / max(se_ivw, 1e-12))))
    else:
        b_ivw, se_ivw, p_ivw, q_stat, q_pval = b_wr, se_wr, p_wr, 0.0, 1.0

    return {
        "lead_rsid": str(lead["clean_rsid"]),
        "lead_pos": int(lead["pos"]),
        "lead_tissue": str(lead["tissue"]),
        "lead_F_stat": round(float(lead["F_stat"]), 2),
        "n_ld_clumped_cis_snps": int(max(1, len(clumped))),
        "clumped_rsids": ";".join(clumped["clean_rsid"].tolist()) if not clumped.empty else str(lead["clean_rsid"]),
        "ld_1000g_eur_verified": bool(ld_verified),
        "max_pairwise_r2": max_pair_r2 if len(clumped) >= 2 else 0.0,
        "wald_beta_plus1sd": b_wr,
        "wald_se": se_wr,
        "wald_p": p_wr,
        "ivw_beta_plus1sd": b_ivw,
        "ivw_se": se_ivw,
        "ivw_p": p_ivw,
        "cochran_Q": round(q_stat, 3),
        "cochran_Q_p": round(q_pval, 4),
    }


def extract_tissue_instruments(
    eq_df: pd.DataFrame, tissue: str, g_start: int, g_end: int
) -> pd.DataFrame:
    t_eq = eq_df[eq_df["tissueSiteDetailId"] == tissue].copy()
    parsed_v = []
    for _, r in t_eq.iterrows():
        vps = str(r["variantId"]).split("_")
        if len(vps) < 4:
            continue
        pos = int(vps[1])
        if not (g_start <= pos <= g_end):
            continue
        ref, alt = vps[2].upper(), vps[3].upper()
        nes = float(r["nes"])
        pv = max(1e-300, float(r["pValue"]))
        z_abs = max(1e-4, float(stats.norm.isf(pv / 2.0)))
        se_exp = abs(nes) / z_abs
        f_st = z_abs ** 2
        if f_st >= 10.0 and abs(nes) > 1e-5:
            parsed_v.append({
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "beta_exp": nes,
                "se_exp": se_exp,
                "p_exp": pv,
                "F_stat": f_st,
                "tissue": tissue,
            })
    return pd.DataFrame(parsed_v)


def evaluate_gene_tissue(
    gene: str,
    role: str,
    drug_dir: int,
    tissue: str,
    exp_clean: pd.DataFrame,
    chrom_clean: str,
    g_start: int,
    g_end: int,
    tbi_indices: dict[str, dict[str, list[int]]],
) -> list[dict[str, Any]]:
    # Harmonize all 4 FinnGen outcomes first, then LD-clump ONCE on the harmonized instrument panel
    harm_by_pheno: dict[str, pd.DataFrame] = {}
    for pheno, (_pheno_label, _n_cases, _n_ctrls, gz_url) in FINNGEN_OUTCOMES.items():
        fg_df = slice_finngen_locus(pheno, gz_url, tbi_indices[pheno], chrom_clean, g_start, g_end)
        if fg_df.empty:
            continue
        merged = pd.merge(exp_clean, fg_df, on="pos", suffixes=("_exp", "_fg"))
        harm_rows = []
        for _, mr in merged.iterrows():
            af = float(mr["af_alt"])
            if is_ambiguous_palindromic(mr["ref_fg"], mr["alt_fg"], af):
                continue
            if mr["ref_exp"] == mr["ref_fg"] and mr["alt_exp"] == mr["alt_fg"]:
                b_out = float(mr["beta"])
            elif mr["ref_exp"] == mr["alt_fg"] and mr["alt_exp"] == mr["ref_fg"]:
                b_out = -float(mr["beta"])
            else:
                continue
            is_common_bi = (
                len(str(mr["ref_fg"])) == 1
                and len(str(mr["alt_fg"])) == 1
                and (0.01 <= af <= 0.99)
            )
            harm_rows.append({
                "pos": int(mr["pos"]),
                "rsid": mr["rsid"],
                "tissue": mr["tissue"],
                "beta_exp": float(mr["beta_exp"]),
                "se_exp": float(mr["se_exp"]),
                "F_stat": float(mr["F_stat"]),
                "beta_out": b_out,
                "se_out": float(mr["se"]),
                "p_out": float(mr["pval"]),
                "is_common_biallelic": is_common_bi,
            })
        if harm_rows:
            harm_by_pheno[pheno] = pd.DataFrame(harm_rows).drop_duplicates(subset=["pos"])

    if not harm_by_pheno:
        return []

    ref_pheno = "N14_ACUTERENFAIL" if "N14_ACUTERENFAIL" in harm_by_pheno else next(iter(harm_by_pheno))
    lead_rsid, clumped_rsids, ld_verified, max_pair_r2 = run_ld_aware_clumping_once(
        harm_by_pheno[ref_pheno], r2_thresh=0.10, max_snps=5
    )

    rows_out: list[dict[str, Any]] = []
    for pheno, (pheno_label, n_cases, n_ctrls, _gz_url) in FINNGEN_OUTCOMES.items():
        if pheno not in harm_by_pheno:
            continue
        df_h = harm_by_pheno[pheno]
        est = run_mr_from_clumped(df_h, lead_rsid, clumped_rsids, ld_verified, max_pair_r2)
        pp_h4 = coloc_abf(
            df_h["beta_exp"].to_numpy(),
            df_h["se_exp"].to_numpy(),
            df_h["beta_out"].to_numpy(),
            df_h["se_out"].to_numpy(),
        )

        # 1) Standardized +1 SD higher gene expression orientation (ZERO ambiguity!)
        b_w_pos = est["wald_beta_plus1sd"]
        or_w_pos = float(np.exp(b_w_pos))
        ci_w_pos_lo = float(np.exp(b_w_pos - 1.96 * est["wald_se"]))
        ci_w_pos_hi = float(np.exp(b_w_pos + 1.96 * est["wald_se"]))

        b_i_pos = est["ivw_beta_plus1sd"]
        or_i_pos = float(np.exp(b_i_pos))
        ci_i_pos_lo = float(np.exp(b_i_pos - 1.96 * est["ivw_se"]))
        ci_i_pos_hi = float(np.exp(b_i_pos + 1.96 * est["ivw_se"]))

        # 2) Pharmacological drug-action mimicking orientation (drug_dir = -1 inhibition / +1 activation)
        b_w_drug = b_w_pos * float(drug_dir)
        or_w_drug = float(np.exp(b_w_drug))
        ci_w_drug_lo = float(np.exp(b_w_drug - 1.96 * est["wald_se"]))
        ci_w_drug_hi = float(np.exp(b_w_drug + 1.96 * est["wald_se"]))

        b_i_drug = b_i_pos * float(drug_dir)
        or_i_drug = float(np.exp(b_i_drug))
        ci_i_drug_lo = float(np.exp(b_i_drug - 1.96 * est["ivw_se"]))
        ci_i_drug_hi = float(np.exp(b_i_drug + 1.96 * est["ivw_se"]))

        # Explicit concordance classification based on primary Lead-SNP Wald Ratio (P < 0.05)
        if est["wald_p"] >= 0.05:
            concordance = "Null (Wald P >= 0.05)"
        elif or_w_drug < 1.0:
            concordance = "Protective / Concordant (Drug Mimicking OR < 1)"
        else:
            concordance = "Adverse / Discordant (Drug Mimicking OR > 1)"

        rows_out.append({
            "gene": gene,
            "mechanism_role": role,
            "drug_action_dir": "Target Inhibition (-1 SD)" if drug_dir < 0 else "Target Activation (+1 SD)",
            "eqtl_tissue": tissue,
            "outcome_code": pheno,
            "outcome_name": pheno_label,
            "outcome_cases": n_cases,
            "outcome_controls": n_ctrls,
            "lead_rsid": est["lead_rsid"],
            "lead_F_stat": est["lead_F_stat"],
            "n_ld_clumped_cis_snps": est["n_ld_clumped_cis_snps"],
            "clumped_rsids": est["clumped_rsids"],
            "ld_1000g_eur_verified": est["ld_1000g_eur_verified"],
            "max_pairwise_r2": est["max_pairwise_r2"],
            # Explicit +1 SD higher expression orientation
            "expr_plus1SD_wald_OR": round(or_w_pos, 4),
            "expr_plus1SD_wald_CI95_lo": round(ci_w_pos_lo, 4),
            "expr_plus1SD_wald_CI95_hi": round(ci_w_pos_hi, 4),
            "wald_p": est["wald_p"],
            "expr_plus1SD_ivw_OR": round(or_i_pos, 4),
            "expr_plus1SD_ivw_CI95_lo": round(ci_i_pos_lo, 4),
            "expr_plus1SD_ivw_CI95_hi": round(ci_i_pos_hi, 4),
            "ivw_p": est["ivw_p"],
            # Explicit drug-mimicking orientation
            "drug_mimicking_wald_OR": round(or_w_drug, 4),
            "drug_mimicking_wald_CI95_lo": round(ci_w_drug_lo, 4),
            "drug_mimicking_wald_CI95_hi": round(ci_w_drug_hi, 4),
            "drug_mimicking_ivw_OR": round(or_i_drug, 4),
            "drug_mimicking_ivw_CI95_lo": round(ci_i_drug_lo, 4),
            "drug_mimicking_ivw_CI95_hi": round(ci_i_drug_hi, 4),
            "cochran_Q_p": est["cochran_Q_p"],
            "coloc_PP_H4": round(pp_h4, 4) if not np.isnan(pp_h4) else None,
            "wald_concordance": concordance,
        })
    return rows_out


def main() -> None:
    print("Loading FinnGen R12 Tabix linear indices...")
    tbi_indices = {
        pheno: parse_tbi_linear_index(pheno, url)
        for pheno, (_, _, _, url) in FINNGEN_OUTCOMES.items()
    }

    mr_results: list[dict[str, Any]] = []
    sens_results: list[dict[str, Any]] = []
    sens_lookup = dict(MULTI_TISSUE_SENSITIVITY_SPECS)

    for gene, role, drug_dir, pref_tissues in TARGET_PANEL:
        ginfo, eqtls = fetch_gtex_gene_info_and_eqtls(gene)
        if not eqtls:
            print(f"  [SKIP] {gene}: no GTEx v10 significant eQTLs")
            continue

        chrom_clean = str(ginfo["chromosome"]).replace("chr", "")
        g_start = max(1, int(ginfo["start"]) - 500_000)
        g_end = int(ginfo["end"]) + 500_000
        eq_df = pd.DataFrame(eqtls)

        # Restrict strictly to biologically allowed tissues that actually have >=1 F>=10 cis-SNP in +-500 kb
        chosen_tissue = None
        chosen_exp = pd.DataFrame()
        for t_cand in pref_tissues:
            if t_cand not in BIOLOGICAL_ALLOWED_TISSUES:
                continue
            cand_df = extract_tissue_instruments(eq_df, t_cand, g_start, g_end)
            if not cand_df.empty:
                chosen_tissue = t_cand
                chosen_exp = cand_df
                break

        if chosen_tissue is None:
            # Try any biologically allowed tissue ordered by minimum pValue
            allowed_df = eq_df[eq_df["tissueSiteDetailId"].isin(BIOLOGICAL_ALLOWED_TISSUES)].sort_values("pValue")
            for t_cand in allowed_df["tissueSiteDetailId"].drop_duplicates().tolist():
                cand_df = extract_tissue_instruments(eq_df, t_cand, g_start, g_end)
                if not cand_df.empty:
                    chosen_tissue = t_cand
                    chosen_exp = cand_df
                    break

        if chosen_tissue is None or chosen_exp.empty:
            print(f"  [SKIP] {gene}: no F>=10 cis-eQTLs in any biologically relevant GTEx v10 tissue")
            continue

        print(
            f"  [{gene:8s}] primary={chosen_tissue:28s} | cis-SNPs (F>=10)={len(chosen_exp):4d} | max F={chosen_exp['F_stat'].max():.1f}"
        )
        rows = evaluate_gene_tissue(
            gene, role, drug_dir, chosen_tissue, chosen_exp, chrom_clean, g_start, g_end, tbi_indices
        )
        mr_results.extend(rows)

        # Multi-tissue sensitivity for key targets
        if gene in sens_lookup:
            for st in sens_lookup[gene]:
                if st not in BIOLOGICAL_ALLOWED_TISSUES:
                    continue
                s_exp = extract_tissue_instruments(eq_df, st, g_start, g_end)
                if s_exp.empty:
                    continue
                s_rows = evaluate_gene_tissue(
                    gene, role, drug_dir, st, s_exp, chrom_clean, g_start, g_end, tbi_indices
                )
                sens_results.extend(s_rows)

    res_df = pd.DataFrame(mr_results)
    # Compute BH-FDR strictly across the disease tests (excluding RX_STATIN positive control)
    dis_mask = res_df["outcome_code"] != "RX_STATIN"
    res_df["wald_fdr_disease"] = np.nan
    res_df["ivw_fdr_disease"] = np.nan
    res_df.loc[dis_mask, "wald_fdr_disease"] = bh_fdr(res_df.loc[dis_mask, "wald_p"].to_numpy(dtype=float))
    res_df.loc[dis_mask, "ivw_fdr_disease"] = bh_fdr(res_df.loc[dis_mask, "ivw_p"].to_numpy(dtype=float))

    res_df.to_csv(OUT_DIR / "drug_target_cis_mr_finngen_r12.csv", index=False, encoding="utf-8-sig")

    if sens_results:
        pd.DataFrame(sens_results).to_csv(
            OUT_DIR / "drug_target_cis_mr_tissue_sensitivity.csv", index=False, encoding="utf-8-sig"
        )

    print(f"\n=== COMPLETED ALL {res_df['gene'].nunique()} TARGETS ({len(res_df)} GENE-OUTCOME TESTS) ===")
    print("Unique tissues used:", sorted(res_df["eqtl_tissue"].unique().tolist()))

    print("\n=== POSITIVE CONTROL: HMGCR -> RX_STATIN ===")
    pos = res_df[res_df["outcome_code"] == "RX_STATIN"]
    print(
        pos[pos["gene"].isin(["HMGCR", "SV2A", "GABRA1", "PKM", "ENO1"])][
            ["gene", "eqtl_tissue", "lead_rsid", "lead_F_stat", "n_ld_clumped_cis_snps", "max_pairwise_r2", "drug_mimicking_wald_OR", "wald_p", "drug_mimicking_ivw_OR", "ivw_p", "coloc_PP_H4"]
        ].to_string(index=False)
    )

    print("\n=== ALL DISEASE OUTCOME SIGNALS (WALD P < 0.10 OR KEY DRUG TARGETS SV2A/GABRA1/CYP11B1/HMGCR/PKM/ENO1) ===")
    dis = res_df[dis_mask].copy()
    show = dis[(dis["wald_p"] < 0.10) | (dis["ivw_p"] < 0.10) | (dis["gene"].isin(["SV2A", "GABRA1", "CYP11B1", "HMGCR", "PKM", "ENO1", "S100A12"]))].sort_values(["outcome_code", "wald_p"])
    print(
        show[
            [
                "gene", "eqtl_tissue", "outcome_code", "n_ld_clumped_cis_snps", "max_pairwise_r2",
                "expr_plus1SD_wald_OR", "drug_mimicking_wald_OR", "wald_p", "wald_fdr_disease",
                "drug_mimicking_ivw_OR", "ivw_p", "coloc_PP_H4", "wald_concordance",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
