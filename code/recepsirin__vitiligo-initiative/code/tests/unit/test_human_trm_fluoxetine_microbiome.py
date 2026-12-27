"""Unit tests for Pre-Registration #22 (human 4-tissue CD8+ scRNA+scTCR, fluoxetine, microbiome, ear skin)."""

from __future__ import annotations

import gzip
import io
import tarfile
from pathlib import Path

import pytest

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.human_trm_fluoxetine_microbiome import (
    ARM_H_TISSUE_PREFIXES,
    UPR_STRESS_8,
    WNT_HTR1A_8,
    evaluate_gse53147_ear_vitiligo,
    evaluate_gse176487_human_trm,
    evaluate_gse273242_microbiome,
    evaluate_gse344141_fluoxetine,
    load_gse53147_series_matrix,
    load_gse176487_human_trm_tar,
    load_gse273242_counts,
    load_gse344141_counts,
    verify_prereg_seal,
)


def test_prereg_22_seal_is_valid() -> None:
    info = verify_prereg_seal()
    assert info["verified"] is True
    assert info["prereg_id"] == "PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1"
    assert len(info["sealed_sha256"]) == 64


def test_prereg_22_seal_detects_tampering(tmp_path: Path) -> None:
    doc = tmp_path / "prereg.md"
    seal = tmp_path / "prereg.sha256"
    doc.write_text("# Tampered\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    seal.write_text("0" * 64 + "  prereg.md  2026-12-06T00:00:00Z\n", encoding="utf-8")
    with pytest.raises(ValueError, match="seal mismatch"):
        verify_prereg_seal(doc_path=doc, seal_path=seal)


def test_arm_h_human_10x_scrna_and_sctcr(tmp_path: Path) -> None:
    tar_path = tmp_path / "GSE176487_RAW.tar"
    base_genes = [
        "CD3D",
        "CD3E",
        "CD3G",
        "CD8A",
        "CD8B",
        "CD4",
        "ITGAE",
        "CD69",
        "CXCR6",
        "IL2RB",
        "IL15RA",
        "GZMB",
        "PRF1",
        "CXCL9",
        "CXCL10",
        "CCR7",
        "SELL",
        "S1PR1",
        "ACTB",
        "GAPDH",
        "RPLP0",
        "IL7R",
        "IL2RG",
        "ZNF683",
        "PDCD1",
        "PDE4B",
        "IFNG",
        "MT-CO1",
    ]
    # Add 210 filler genes so synthetic cells pass n_genes >= 200 QC
    features = [*base_genes, *(f"GENE{i}" for i in range(210))]
    n_feat = len(features)
    n_cells = 25

    def _add_gz(tf: tarfile.TarFile, name: str, text: str) -> None:
        raw = gzip.compress(text.encode("utf-8"))
        info = tarfile.TarInfo(name=name)
        info.size = len(raw)
        tf.addfile(info, io.BytesIO(raw))

    with tarfile.open(tar_path, "w") as tf:
        for tissue, (gex_pref, tcr_pref) in ARM_H_TISSUE_PREFIXES.items():
            bcs = [f"{tissue}_CELL{c:02d}-1" for c in range(n_cells)]
            _add_gz(tf, f"{gex_pref}_barcodes.tsv.gz", "\n".join(bcs) + "\n")
            ft_lines = [
                f"ENSG{i:011d}\t{g}\tGene Expression" for i, g in enumerate(features, start=1)
            ]
            _add_gz(tf, f"{gex_pref}_features.tsv.gz", "\n".join(ft_lines) + "\n")

            entries: list[str] = []
            for c_idx in range(n_cells):
                col = c_idx + 1
                for g_idx, g in enumerate(features, start=1):
                    if g == "CD4":
                        cnt = 0
                    elif g in ("CD3D", "CD8A", "CD8B"):
                        cnt = 20
                    elif g in ("ACTB", "GAPDH", "RPLP0"):
                        cnt = 40
                    elif g == "MT-CO1":
                        cnt = 5
                    elif g in ("CD69", "ITGAE", "CXCR6", "GZMB", "IL2RB"):
                        cnt = 35 if tissue in ("Skin", "Tumor") else 1
                    elif g in ("S1PR1", "CCR7", "SELL"):
                        cnt = 0 if tissue in ("Skin", "Tumor") else 25
                    elif g.startswith("GENE"):
                        cnt = 2
                    else:
                        cnt = 2
                    if cnt > 0:
                        entries.append(f"{g_idx} {col} {cnt}")
            mtx = (
                "%%MatrixMarket matrix coordinate integer general\n"
                f"{n_feat} {n_cells} {len(entries)}\n" + "\n".join(entries) + "\n"
            )
            _add_gz(tf, f"{gex_pref}_matrix.mtx.gz", mtx)

            # Paired TRB contigs: 20 exclusive + 5 shared clones between Skin and Blood
            tcr_lines = [
                "barcode,is_cell,contig_id,high_confidence,length,chain,v_gene,d_gene,j_gene,c_gene,full_length,productive,cdr3,cdr3_nt,reads,umis,raw_clonotype_id,raw_consensus_id"
            ]
            for c_idx, bc in enumerate(bcs):
                cdr3 = f"CASSSHARED{c_idx}F" if c_idx < 5 else f"CASS{tissue.upper()}{c_idx}F"
                tcr_lines.append(
                    f"{bc},True,{bc}_c1,True,450,TRB,TRBV1,None,TRBJ1,TRBC1,True,True,{cdr3},AAA,100,10,cl{c_idx},cs{c_idx}"
                )
            _add_gz(
                tf, f"{tcr_pref}_filtered_contig_annotations.csv.gz", "\n".join(tcr_lines) + "\n"
            )

    tissues = load_gse176487_human_trm_tar(tar_path)
    res = evaluate_gse176487_human_trm(tissues)
    assert (
        res["h1_double_dissociation"]["verdict"]
        == "HUMAN_FACS_CD8_STRM_DOUBLE_DISSOCIATION_CONFIRMED"
    )
    assert res["h2_paired_sctcr_residency"]["verdict"] == "HUMAN_SCTCR_SKIN_RESIDENCY_COUPLED"
    assert res["h2_paired_sctcr_residency"]["frac_skin_clones_absent_in_blood"] == pytest.approx(
        0.8
    )


def test_arm_f_fluoxetine_parser_and_verdicts(tmp_path: Path) -> None:
    gz_path = tmp_path / "GSE344141.txt.gz"
    genes = list(
        dict.fromkeys(
            [
                *WNT_HTR1A_8,
                *MCSC_CORE_GENES,
                *MEL_DIFF_GENES,
                *UPR_STRESS_8,
                "STAT1",
                "S1PR1",
                "ACTB",
                "GAPDH",
                "RPLP0",
            ]
        )
    )
    ens_to_sym = {f"ENSMUSG{i:011d}": g for i, g in enumerate(genes, start=1)}
    cols = [
        "Ctrl_Replicate_1",
        "Ctrl_Replicate_2",
        "Ctrl_Replicate_3",
        "RPT_Replicate_1",
        "RPT_Replicate_2",
        "RPT_Replicate_3",
        "Flu_Replicate_1",
        "Flu_Replicate_2",
        "Flu_Replicate_3",
        "NB-UVB_Replicate_1",
        "NB-UVB_Replicate_2",
        "NB-UVB_Replicate_3",
    ]
    rows = ["\t".join(["#Geneid", *cols])]
    for ens, sym in ens_to_sym.items():
        vals = []
        for idx, col in enumerate(cols, start=1):
            if sym in WNT_HTR1A_8 and col.startswith("Flu_"):
                v = 400 + idx * 5
            elif sym in WNT_HTR1A_8:
                v = 50 + idx
            elif sym == "ACTB":
                v = 50000
            elif sym == "S1PR1":
                v = 100
            else:
                v = 100
            vals.append(str(v))
        rows.append("\t".join([ens, *vals]))
    gz_path.write_bytes(gzip.compress(("\n".join(rows) + "\n").encode("utf-8")))

    samples = load_gse344141_counts(gz_path, ens_to_sym)
    res = evaluate_gse344141_fluoxetine(samples)
    assert res["f1_flu_vs_rpt"]["verdict"] == "FLUOXETINE_MOBILIZES_MCSC_OR_WNT"
    assert res["f2_s1pr1"]["verdict"] == "S1PR1_FLU_UVB_WHOLE_SKIN_CONSTANT"


def test_arm_g_microbiome_parser_and_verdicts(tmp_path: Path) -> None:
    gz_path = tmp_path / "GSE273242.txt.gz"
    sample_cols = [
        *(f"NoinductionABX00{i}_count" for i in range(1, 7)),
        *(f"VitiligoABX00{i}_count" for i in range(1, 7)),
        *(f"Noinduction00{i}_count" for i in range(1, 10)),
        *(f"Vehicle00{i}_count" for i in range(1, 4)),
        *(f"Ctrl-HA-{i}_count" for i in range(1, 6)),
        *(f"Vitiligo00{i}_count" for i in range(1, 10)),
    ]
    genes = list(
        dict.fromkeys(
            [
                *MEL_DIFF_GENES,
                *MCSC_CORE_GENES,
                *UPR_STRESS_8,
                "STAT1",
                "IRF1",
                "CXCL9",
                "CXCL10",
                "GBP2B",
                "GBP2",
                "IDO1",
                "TAP1",
                "B2M",
                "PSMB8",
                "WARS1",
                "SOCS1",
                "CD274",
                "JAK2",
                "S1PR1",
                "ACTB",
                "GAPDH",
                "RPLP0",
            ]
        )
    )
    rows = ["\t".join(["id", *sample_cols, "Symbol"])]
    for i, sym in enumerate(genes, start=1):
        vals = []
        for c_idx, col in enumerate(sample_cols, start=1):
            if sym == "ACTB":
                v = 50000
            elif sym == "S1PR1":
                v = 80
            elif sym in MEL_DIFF_GENES:
                v = 20 + c_idx if col.startswith("Vitiligo00") else 400 + c_idx
            elif sym in (
                "STAT1",
                "IRF1",
                "CXCL9",
                "CXCL10",
                "GBP2B",
                "GBP2",
                "IDO1",
                "TAP1",
                "B2M",
                "PSMB8",
                "WARS1",
                "SOCS1",
                "CD274",
                "JAK2",
            ):
                if col.startswith("Vitiligo00"):
                    v = 500 + c_idx
                elif col.startswith("VitiligoABX"):
                    v = 120 + c_idx
                else:
                    v = 60 + c_idx
            elif sym in UPR_STRESS_8 and col.startswith("Ctrl-HA-"):
                v = 400 + c_idx
            else:
                v = 80 + c_idx
            vals.append(str(v))
        rows.append("\t".join([f"ENSMUSG{i:011d}", *vals, sym]))
    gz_path.write_bytes(gzip.compress(("\n".join(rows) + "\n").encode("utf-8")))

    samples = load_gse273242_counts(gz_path, {})
    res = evaluate_gse273242_microbiome(samples)
    assert res["g1_vitiligo_vs_wt"]["verdict"] == "TAIL_VITILIGO_CONSERVATION_CONFIRMED"
    assert res["g2_abx_rescue"]["verdict"] == "ABX_ATTENUATES_VITILIGO_SIGNATURE"
    assert res["g3_hippuric_acid"]["verdict"] == "HIPPURIC_ACID_STRESS_WITHOUT_IFN"
    assert res["g4_s1pr1"]["verdict"] == "S1PR1_TAIL_VITILIGO_CONSTANT"


def test_arm_e_ear_vitiligo_microarray_and_verdicts(tmp_path: Path) -> None:
    gpl_path = tmp_path / "GPL6887.annot.gz"
    mtx_path = tmp_path / "GSE53147_series_matrix.txt.gz"
    genes = [
        "STAT1",
        "IRF1",
        "CXCL9",
        "CXCL10",
        "CXCL11",
        "GBP2B",
        "GBP2",
        "IDO1",
        "TAP1",
        "B2M",
        "PSMB8",
        "PSMB9",
        "WARS",
        "SOCS1",
        "CD274",
        "JAK2",
        "S1PR1",
        "TYR",
        "DCT",
        "ACTB",
        "GAPDH",
        "RPLP0",
    ]
    gpl_lines = ["!platform_table_begin", "ID\tGene title\tGene symbol"]
    mtx_lines = [
        '!Sample_title\t"Control mouse 1"\t"Control mouse 2"\t"Control mouse 3"\t"Vitiligo mouse 1"\t"Vitiligo mouse 2"\t"Vitiligo mouse 3"',
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"\t"GSM5"\t"GSM6"',
        "!series_matrix_table_begin",
        '"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"\t"GSM5"\t"GSM6"',
    ]
    for i, sym in enumerate(genes, start=1):
        pid = f"ILMN_{i:05d}"
        gpl_lines.append(f"{pid}\tTitle {sym}\t{sym}")
        if sym in ("S1PR1", "ACTB", "GAPDH", "RPLP0", "TYR", "DCT"):
            vals = [200.0 + k for k in range(6)]
        else:
            vals = [100.0 + k for k in range(3)] + [800.0 + k * 5 for k in range(3)]
        mtx_lines.append(f'"{pid}"\t' + "\t".join(f"{v:.2f}" for v in vals))
    gpl_lines.append("!platform_table_end")
    mtx_lines.append("!series_matrix_table_end")

    gpl_path.write_bytes(gzip.compress(("\n".join(gpl_lines) + "\n").encode("utf-8")))
    mtx_path.write_bytes(gzip.compress(("\n".join(mtx_lines) + "\n").encode("utf-8")))

    samples = load_gse53147_series_matrix(mtx_path, gpl_path)
    res = evaluate_gse53147_ear_vitiligo(samples)
    assert res["e1_modules"]["verdict"] == "EAR_VITILIGO_IFN_CONFIRMED"
    assert res["e2_s1pr1"]["verdict"] == "S1PR1_EAR_VITILIGO_CONSTANT"
