import hashlib
import json
import pathlib

import anndata as ad
import pandas as pd


ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)


def sha256(path, chunk=8 * 1024 * 1024):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


entries = [
    # GSE71982
    ("GSE71982", "required", "work/data/GSE71982_RSEM_Counts_Matrix.txt.gz", 4202845, "小鼠 RSEM counts"),
    ("GSE71982", "required", "work/data/GSE71982_RSEM_TPM_Matrix.txt.gz", 5921111, "小鼠 RSEM TPM"),
    ("GSE71982", "required", "work/data/GSE71982_P1_Coch__FACs__PhenoData.txt.gz", 566, "耳蜗 FACs 表型"),
    ("GSE71982", "required", "work/data/GSE71982_P1_Coch__nonFACs__PhenoData.txt.gz", 1631, "耳蜗 nonFACs 表型"),
    ("GSE71982", "required", "work/data/GSE71982_P1_Utricle_PhenoData.txt.gz", 2893, "前庭表型"),
    # Planned human cell-level objects
    ("GSE213796", "required", "work/wp3/human_inner_ear_42cc6a14.h5ad", 1458020993, "人内耳 15399 细胞作者注释对象"),
    ("GSE214099", "required", "work/wp3/human_ieo_full_1b1160a3.h5ad", 4746720886, "人内耳类器官全量 50207 细胞混合 sc/snRNA 对象"),
    ("GSE213796", "required_raw_matrix", "work/data/GEO_raw/GSE213796/GSE213796_RAW.tar", 197703680, "GEO 原始矩阵 tar：3 个 snRNA 文库的 barcode/features/MTX"),
    ("GSE214099", "required_raw_matrix", "work/data/GEO_raw/GSE214099/GSE214099_RAW.tar", 463636480, "GEO 原始矩阵 tar：7 个 sc/snRNA 文库的 barcode/features/MTX"),
    ("GSE214099", "used_analysis", "work/wp3/human_ieo_scrna_a9d1d74f.h5ad", 2152014572, "类器官 scRNA-only 22742 细胞对象；WP3 跨域分析使用"),
    # Independent human validation
    ("GSE207817", "additional", "work/wp3/human_utricle_sensory_64a812d4.h5ad", 973478566, "人前庭感觉上皮 10195 细胞；Type I/II HC"),
    # Aggregate context
    ("GSE213796/GSE214099", "auxiliary", "work/wp3/human_inner_ear_4755a12d.h5ad", 3807408, "18 类平均表达矩阵；仅人组织聚合审计"),
    # Optional GSE137299 scale-up
    ("GSE137299", "optional_completed", "work/data/GSE137299/GSE137299_E14_Normalized_Counts.txt.gz", 95387455, "小鼠 E14"),
    ("GSE137299", "optional_completed", "work/data/GSE137299/GSE137299_E16_Normalized_Counts.txt.gz", 100621566, "小鼠 E16"),
    ("GSE137299", "optional_completed", "work/data/GSE137299/GSE137299_P1_Normalized_Counts.txt.gz", 152385997, "小鼠 P1"),
    ("GSE137299", "optional_completed", "work/data/GSE137299/GSE137299_P7_Normalized_Counts.txt.gz", 57710215, "小鼠 P7"),
    # Models
    ("Geneformer-V2-104M", "required", "work/models/Geneformer-V2-104M/model.safetensors", 417571156, "主模型权重"),
    ("Geneformer-V2-104M", "required", "work/models/Geneformer-V2-104M/config.json", 590, "模型配置"),
    ("Geneformer-V2-104M", "required", "work/data/Geneformer_gc104M_token_dictionary.pkl", 425590, "主词表"),
    ("Geneformer-V2-104M", "required", "work/data/Geneformer_gc104M_gene_median.pkl", 1512661, "主归一化 median"),
    ("Geneformer gc30M", "sensitivity", "work/data/Geneformer_gc30M_token_dictionary.pkl", 788424, "敏感性词表"),
    ("Geneformer gc30M", "sensitivity", "work/data/Geneformer_gc30M_gene_name_id.pkl", 1117117, "基因名到 Ensembl"),
    ("Geneformer gc104M", "required", "work/data/Geneformer_gc104M_gene_name_id.pkl", 1660882, "基因名到 Ensembl"),
    ("scGPT whole-human", "required", "work/models/scGPT_whole_human/best_model.pt", 205385258, "主模型权重"),
    ("scGPT whole-human", "required", "work/models/scGPT_whole_human/vocab.json", 1317639, "主词表"),
    ("scGPT whole-human", "required", "work/models/scGPT_whole_human/args.json", 1300, "训练参数"),
    ("scGPT default gene vocab", "sensitivity", "work/data/scGPT_default_gene_vocab.json", 940574, "whole-human 官方词表副本"),
    ("scGPT census vocab", "sensitivity", "work/data/scGPT_default_census_vocab.json", 1317585, "census 官方敏感性词表"),
    # Mapping resources
    ("NCBI gene_orthologs", "required", "work/data/ncbi_gene_orthologs.gz", 131950955, "正式主映射原始表"),
    ("NCBI mouse gene_info", "required", "work/data/ncbi_mouse_gene_info.gz", 3941352, "小鼠 symbol/GeneID"),
    ("NCBI human gene_info", "required", "work/data/ncbi_human_gene_info.gz", 5186509, "人 symbol/GeneID/Ensembl"),
    ("g:Orth raw snapshot", "sensitivity", "work/wp1/gorth_raw.tsv", 2697360, "g:Orth 原始多映射快照"),
    ("HCOP human-mouse six-column", "required", "work/data/HCOP/human_mouse_hcop_six_column.txt.gz", 2310135, "HCOP 全表直连六列版"),
    ("HCOP human-mouse fifteen-column", "required", "work/data/HCOP/human_mouse_hcop_fifteen_column.txt.gz", 3454647, "HCOP 全表直连十五列版，含 mouse/human symbol 与 support"),
]


rows = []
for accession, role, rel, expected, desc in entries:
    path = ROOT / rel
    exists = path.exists()
    size = path.stat().st_size if exists else None
    rows.append(
        {
            "accession_or_resource": accession,
            "role": role,
            "path": rel,
            "description": desc,
            "expected_bytes": expected,
            "actual_bytes": size,
            "status": "complete" if exists and size == expected else ("mismatch" if exists else "missing"),
            "sha256": sha256(path) if exists else "",
        }
    )

# Structural checks for the large annotated objects.
shape_checks = {}
for accession, rel in [
    ("GSE213796", "work/wp3/human_inner_ear_42cc6a14.h5ad"),
    ("GSE214099_full", "work/wp3/human_ieo_full_1b1160a3.h5ad"),
    ("GSE214099_scRNA", "work/wp3/human_ieo_scrna_a9d1d74f.h5ad"),
    ("GSE207817", "work/wp3/human_utricle_sensory_64a812d4.h5ad"),
]:
    path = ROOT / rel
    a = ad.read_h5ad(path, backed="r")
    shape_checks[accession] = {
        "n_obs": int(a.n_obs),
        "n_vars": int(a.n_vars),
        "obs_columns": list(a.obs.columns),
        "readable": True,
    }
    a.file.close()

audit = pd.DataFrame(rows)
audit.to_csv(OUT / "数据库完整性审计.csv", index=False)

summary = {
    "total_files": len(audit),
    "complete": int((audit["status"] == "complete").sum()),
    "missing": int((audit["status"] == "missing").sum()),
    "mismatch": int((audit["status"] == "mismatch").sum()),
    "total_bytes": int(audit.loc[audit["status"] == "complete", "actual_bytes"].sum()),
    "shapes": shape_checks,
}
(OUT / "数据库完整性审计_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(summary, ensure_ascii=False, indent=2))
print(audit[["accession_or_resource", "role", "status", "actual_bytes"]].to_string(index=False))
