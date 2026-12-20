"""Live Cloud Run NVIDIA L4 GPU runner for google/cellgemma-e4b (rev 6212145) + Parse-10M PBMCs.

Zero synthetic fixtures, zero simulated cells, zero HF /api/ metadata calls:
1. Loads pre-extracted real human donor PBS CD14+ Monocyte single-cell counts from
   /mnt/runs/real_m0b_m2_6212145/real_parse_pbmc_controls.json (extracted from slaf-project/Parse-10M).
2. Streams google/cellgemma-e4b (SHA 6212145e0131d3744171739ea5232afc6aaa7c76) files directly via
   CDN /resolve/<SHA>/<path> URLs onto gs://cork-weights-us-central1 (/mnt/weights) in 16 MiB chunks
   (zero /api/ calls, zero /tmp usage, automatic Retry-After backoff).
3. Loads Gemma4ForCausalLM in bfloat16 strictly on cuda:0 (0 CPU offload) and executes live generation
   + safetensors ExpressionDecoder reconstruction across M2, immune dissociation, and the 7-rung
   chito-oligosaccharide ladder, writing incrementally to gs://cork-runs-us-central1 (/mnt/runs).
"""
from __future__ import annotations

import json
import os
import pathlib
import shutil
import time
from typing import Any
import urllib.error
import urllib.request

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

from cork import PINNED_CELLGEMMA_REPO, PINNED_CELLGEMMA_SHA
from cork.arm_scoring import evaluate_separation
from cork.contracts import (
    AnyPerturbation,
    CombinatorialPerturbation,
    GeneticPerturbation,
    SmallMoleculePerturbation,
)
from cork.data.kg_sentences import KgSentenceIndex
from cork.decode.expression_decoder import PureExpressionDecoder
from cork.decode.registry import resolve_upstream_decoder_subpath
from cork.inference.gce_launcher import assert_all_cuda_no_cpu_offload
from cork.parse.residuals import MalformedResidualTokenError, parse_residual_sequence
from cork.prereg import load_cytokine_symbol_map, load_frozen_preregistration
from cork.prompt.builder import build_prompt_bundle
from cork.prompt.perturbations import resolve_cytokine_perturbation

WEIGHTS_MNT = pathlib.Path(os.environ.get("CORK_WEIGHTS_MNT", "/mnt/weights"))
RUNS_MNT = pathlib.Path(os.environ.get("CORK_RUNS_MNT", "/mnt/runs"))
APP_ROOT = pathlib.Path("/app")

STATIC_CELLGEMMA_FILES: tuple[str, ...] = (
    "config.json",
    "controls_sample.json",
    "generation_config.json",
    "kg_sentences.json",
    "model.safetensors.index.json",
    "tokenizer.json",
    "tokenizer_config.json",
    "decoders/parse/config.json",
    "decoders/parse/mean_delta_global.json",
    "decoders/parse/model.safetensors",
    "decoders/tahoe/config.json",
    "decoders/tahoe/mean_delta_global.json",
    "decoders/tahoe/model.safetensors",
    "decoders/k562/config.json",
    "decoders/k562/mean_delta_global.json",
    "decoders/k562/model.safetensors",
    "model-00001-of-00003.safetensors",
    "model-00002-of-00003.safetensors",
    "model-00003-of-00003.safetensors",
)


def _download_cdn_file(rel_path: str, dst: pathlib.Path) -> None:
    url = f"https://huggingface.co/{PINNED_CELLGEMMA_REPO}/resolve/{PINNED_CELLGEMMA_SHA}/{rel_path}"
    headers = {"User-Agent": "cork-cellgemma-runner/0.1"}
    hf_tok = os.environ.get("HF_TOKEN", "").strip()
    if hf_tok:
        headers["Authorization"] = f"Bearer {hf_tok}"

    dst.parent.mkdir(parents=True, exist_ok=True)
    part = dst.with_suffix(dst.suffix + ".part")

    for attempt in range(1, 7):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=300) as resp:
                with part.open("wb") as out_f:
                    shutil.copyfileobj(resp, out_f, length=16 * 1024 * 1024)
            part.replace(dst)
            return
        except urllib.error.HTTPError as exc:
            part.unlink(missing_ok=True)
            if exc.code in (429, 500, 502, 503, 504) and attempt < 6:
                retry_hdr = exc.headers.get("Retry-After") if exc.headers else None
                wait_s = int(retry_hdr) + 3 if (retry_hdr and retry_hdr.isdigit()) else min(130, 15 * attempt)
                print(f"[CDN Retry {attempt}/6] HTTP {exc.code} on {rel_path}; sleeping {wait_s}s...", flush=True)
                time.sleep(wait_s)
                continue
            raise


def sync_pinned_model_to_gcs_mount(gcs_model_dir: pathlib.Path) -> pathlib.Path:
    """Ensure pinned CellGemma checkpoint + decoders exist as plain files on GCS mount (zero /api/ calls)."""
    ready_marker = gcs_model_dir / "READY_6212145.txt"
    if ready_marker.is_file():
        print(f"[Weights] Found cached checkpoint on GCS mount: {gcs_model_dir}", flush=True)
        return gcs_model_dir

    gcs_model_dir.mkdir(parents=True, exist_ok=True)
    total = len(STATIC_CELLGEMMA_FILES)
    for idx, rf in enumerate(STATIC_CELLGEMMA_FILES, start=1):
        dst = gcs_model_dir / rf
        if dst.is_file() and dst.stat().st_size > 0:
            print(f"[Weights {idx}/{total}] Already cached on GCS: {rf} ({dst.stat().st_size / 1e6:.1f} MB)", flush=True)
            continue
        t_f = time.time()
        print(f"[Weights {idx}/{total}] Streaming {rf} directly from CDN -> GCS...", flush=True)
        _download_cdn_file(rf, dst)
        mb = dst.stat().st_size / 1e6
        print(f"[Weights {idx}/{total}] Saved {rf} ({mb:.1f} MB in {time.time() - t_f:.1f}s)", flush=True)

    ready_marker.write_text(PINNED_CELLGEMMA_SHA + "\n", encoding="utf-8")
    print(f"[Weights] All {total} pinned files cached to {gcs_model_dir}", flush=True)
    return gcs_model_dir


def main() -> None:
    t_start = time.time()
    out_dir = RUNS_MNT / "real_m0b_m2_6212145"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA GPU required — refusing CPU execution.")
    gpu_name = torch.cuda.get_device_name(0)
    gpu_total_mib = round(torch.cuda.get_device_properties(0).total_memory / (1024 ** 2), 1)
    print(f"[GPU] {gpu_name} ({gpu_total_mib} MiB VRAM)", flush=True)

    prereg = load_frozen_preregistration(APP_ROOT)
    cyto_map = load_cytokine_symbol_map(APP_ROOT)

    parse_ctrl_path = out_dir / "real_parse_pbmc_controls.json"
    if not parse_ctrl_path.is_file():
        raise FileNotFoundError(f"Expected pre-extracted real Parse-10M control cell at {parse_ctrl_path}")
    real_parse_ctrl = json.loads(parse_ctrl_path.read_text(encoding="utf-8"))
    print(
        f"[Parse-10M] Loaded real donor monocyte control: {real_parse_ctrl['cell_identifier']} "
        f"(n_cells={real_parse_ctrl['aggregated_single_cell_count']}, pos_genes={real_parse_ctrl['positive_gene_count']})",
        flush=True,
    )

    treg_ctrl_path = out_dir / "real_parse_cd4_treg_controls.json"
    if not treg_ctrl_path.is_file():
        raise FileNotFoundError(f"Expected pre-extracted zero-shot Parse-10M Treg control cell at {treg_ctrl_path}")
    real_treg_ctrl = json.loads(treg_ctrl_path.read_text(encoding="utf-8"))
    print(
        f"[Parse-10M Zero-Shot] Loaded real donor Treg control: {real_treg_ctrl['cell_identifier']} "
        f"(n_cells={real_treg_ctrl['aggregated_single_cell_count']}, pos_genes={real_treg_ctrl['positive_gene_count']})",
        flush=True,
    )

    gcs_model_dir = sync_pinned_model_to_gcs_mount(WEIGHTS_MNT / "cellgemma_e4b_6212145")

    # Copy small metadata/decoder files (<90 MB) to local /tmp for fast mmap reads
    local_ref = pathlib.Path("/tmp/cork_local_ref")
    for dec_key in ("parse", "tahoe", "k562"):
        sub = resolve_upstream_decoder_subpath(dec_key).split("/")[-1]
        dst_d = local_ref / "decoders" / sub
        dst_d.mkdir(parents=True, exist_ok=True)
        for fn in ("config.json", "mean_delta_global.json", "model.safetensors"):
            shutil.copyfile(gcs_model_dir / "decoders" / sub / fn, dst_d / fn)
    for fn in ("kg_sentences.json", "controls_sample.json"):
        shutil.copyfile(gcs_model_dir / fn, local_ref / fn)

    parse_dec = PureExpressionDecoder.from_local_bundle(local_ref, "parse")
    tahoe_dec = PureExpressionDecoder.from_local_bundle(local_ref, "tahoe")
    k562_dec = PureExpressionDecoder.from_local_bundle(local_ref, "k562")

    kg_index = KgSentenceIndex(local_ref / "kg_sentences.json")
    kg_dict = json.loads((local_ref / "kg_sentences.json").read_text(encoding="utf-8"))
    gene_vocab = {str(k).upper() for k in kg_dict.keys()}

    # Export expanded kg_sentences.subset.json for local Mac TelemetryEngine parity
    subset_wanted = {
        "CHIT1", "CHIA", "CHI3L1", "FIBCD1", "CLEC7A", "TLR2", "MRC1", "LGALS3", "NCR2", "CARD9",
        "CGAS", "STING1", "IFNAR1", "IFNAR2", "IRF3", "TBK1", "STAT1", "STAT2", "MAVS", "NFKB1",
        "NLRP3", "PYCARD", "CARD8", "CASP1", "CASP4", "CASP5", "GSDMD", "IL1R1", "IL18", "AIM2",
        "NLRC5", "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "CD86", "CD163",
        "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "RSAD2", "OAS1", "CXCL9", "CXCL10", "CXCL11",
        "CD40", "ICOSLG", "TNFSF13B", "PRDM1", "XBP1", "JCHAIN",
        "IL1B", "IL6", "TNF", "PTGS2", "CXCL8", "S100A8", "S100A9", "CCL2", "CCL7",
        "MYC", "BCL2L11", "TP53", "NR3C1", "NFE2L2", "HMOX1", "NQO1", "FKBP5", "TSC22D3",
        "GAPDH", "ACTB", "RPL13A", "PPIA", "GUSB", "TBP", "HPRT1",
        # Steroid-sparing CRS & Zero-Shot CD4/Treg discovery targets + pathway markers
        "IRAK4", "TYK2", "PDE4B", "RIPK1", "HDAC6", "ACOD1", "STAT3", "STAT5A", "STAT5B", "PTPN2",
        "JAK1", "JAK2", "MAPK14", "RELA", "TRAF6", "MYD88", "RIPK3", "ZBP1",
        "FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "RORC", "IL17A", "IL17F", "IL23R",
        "TCF7", "LEF1", "IL7R", "IL10", "GZMB", "CCR6", "CCR7", "CD83", "LY75", "FSCN1", "LAMP3",
        "CLEC10A", "LRP1", "MARCHF1", "VSIG4", "MAFB", "CDKN1A", "GADD45A", "HSP90AA1", "HSP90B1",
        "CALR", "SQSTM1", "ATF3", "ICOS", "SOCS1", "SOCS3", "TBX21", "GATA3", "CSF2", "IFNG", "IL2",
    }
    for syms_val in cyto_map.values():
        if syms_val:
            subset_wanted.update(syms_val)
    kg_subset = {k: kg_dict[k] for k in sorted(subset_wanted) if k in kg_dict}
    (out_dir / "kg_sentences.subset.json").write_text(
        json.dumps(kg_subset, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"[KG Subset] Exported {len(kg_subset)} keys to {out_dir / 'kg_sentences.subset.json'}", flush=True)
    del kg_dict

    controls_all = json.loads((local_ref / "controls_sample.json").read_text(encoding="utf-8"))

    print(f"[LM] Loading CellGemma from {gcs_model_dir} onto cuda:0 (bfloat16, offline, native PyTorch CUDA)...", flush=True)
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    t_load = time.time()
    tokenizer = AutoTokenizer.from_pretrained(str(gcs_model_dir), local_files_only=True)
    lm = AutoModelForCausalLM.from_pretrained(
        str(gcs_model_dir),
        dtype=torch.bfloat16,
        device_map={"": 0},
        low_cpu_mem_usage=True,
        local_files_only=True,
        use_kernels=False,
    ).eval()
    assert_all_cuda_no_cpu_offload(getattr(lm, "hf_device_map", {"": 0}))
    weights_vram_mib = round(torch.cuda.memory_allocated(0) / (1024 ** 2), 1)
    print(
        f"[LM] Loaded in {time.time() - t_load:.1f}s | Weights VRAM = {weights_vram_mib} / {gpu_total_mib} MiB",
        flush=True,
    )

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [eid for eid in (tokenizer.eos_token_id, eot_id) if eid is not None]

    tahoe_genes = tuple(str(g).upper() for g in controls_all["tahoe"]["genes"])
    tahoe_c0 = tuple(float(v) for v in controls_all["tahoe"]["cells"][0]["expression"])
    k562_genes = tuple(str(g).upper() for g in controls_all["k562"]["genes"])
    k562_c0 = tuple(float(v) for v in controls_all["k562"]["cells"][0]["expression"])
    parse_genes = tuple(str(g).upper() for g in real_parse_ctrl["genes"])
    parse_c0 = tuple(float(v) for v in real_parse_ctrl["expression"])
    parse_cid = str(real_parse_ctrl["cell_identifier"])
    treg_genes = tuple(str(g).upper() for g in real_treg_ctrl["genes"])
    treg_c0 = tuple(float(v) for v in real_treg_ctrl["expression"])
    treg_cid = str(real_treg_ctrl["cell_identifier"])

    jobs: list[tuple[str, str, str, tuple[str, ...], tuple[float, ...], PureExpressionDecoder, AnyPerturbation, str]] = [
        (
            "adjuvant_provocation_reference",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            resolve_cytokine_perturbation("IFN-beta", cyto_map),
            "IFN-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "m4c_pycard_knockdown_dissociation",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(
                    GeneticPerturbation("PYCARD", "knockdown", is_genotype_proxy=False),
                    resolve_cytokine_perturbation("IFN-beta", cyto_map),
                )
            ),
            "PYCARD Knockdown + IFN-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "dexamethasone_orthogonal_control",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            SmallMoleculePerturbation(
                drug_name="Dexamethasone",
                canonical_smiles="C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
                concentration_um=1.0,
            ),
            "Dexamethasone (1.0 uM) on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "tier_a_nlrp3_gof_overreactor",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(
                    GeneticPerturbation(
                        "NLRP3",
                        "activation",
                        is_genotype_proxy=True,
                        genotype_proxy_label="genotype_proxy_nlrp3_q705k_gof",
                    ),
                    resolve_cytokine_perturbation("IL-1-beta", cyto_map),
                )
            ),
            "NLRP3 Activation + IL-1-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "tier_b_sting1_hypomorph_contested",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(
                    GeneticPerturbation(
                        "STING1",
                        "knockdown",
                        is_genotype_proxy=True,
                        genotype_proxy_label="genotype_proxy_sting1_hypomorph_contested",
                    ),
                    resolve_cytokine_perturbation("IFN-beta", cyto_map),
                )
            ),
            "STING1 Knockdown + IFN-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "il1b_direct_provocation_parse",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            resolve_cytokine_perturbation("IL-1-beta", cyto_map),
            "IL-1-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "pycard_knockdown_plus_il1b_parse",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(
                    GeneticPerturbation("PYCARD", "knockdown", is_genotype_proxy=False),
                    resolve_cytokine_perturbation("IL-1-beta", cyto_map),
                )
            ),
            "PYCARD Knockdown + IL-1-beta on Parse-10M Donor PBS CD14+ Monocytes",
        ),
        (
            "m2_panobinostat_tahoe",
            "tahoe",
            "tahoe_controls_sample_c0",
            tahoe_genes,
            tahoe_c0,
            tahoe_dec,
            SmallMoleculePerturbation(
                drug_name="Panobinostat",
                canonical_smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
                concentration_um=0.5,
            ),
            "M2 Benchmark: Panobinostat 0.5 uM on Tahoe Cell 0",
        ),
        (
            "m2_myc_knockdown_k562",
            "k562",
            "k562_controls_sample_c0",
            k562_genes,
            k562_c0,
            k562_dec,
            GeneticPerturbation("MYC", "knockdown", is_genotype_proxy=False),
            "M2 Benchmark: MYC Knockdown on K562 Cell 0",
        ),
    ]

    for rung in prereg.oligo_rungs:
        r_idx = int(rung["rung"])
        mw = float(rung["mw_da"])
        dname = str(rung["drug_name"])
        jobs.append(
            (
                f"oligo_ladder_rung_{r_idx}_5uM",
                "tahoe",
                "tahoe_controls_sample_c0",
                tahoe_genes,
                tahoe_c0,
                tahoe_dec,
                SmallMoleculePerturbation(
                    drug_name=dname,
                    canonical_smiles=str(rung["smiles_closed_pyranose"]),
                    concentration_um=5.0,
                    rung_index=r_idx,
                    mw_da=mw,
                ),
                f"Oligo Rung {r_idx}: {dname} ({mw} Da @ 5.0 uM)",
            )
        )

    # 16 Steroid-Sparing Cytokine-Storm Uncoupler Discovery Runs
    crs_storm_components = (
        resolve_cytokine_perturbation("IFN-gamma", cyto_map),
        resolve_cytokine_perturbation("TNF-alpha", cyto_map),
        resolve_cytokine_perturbation("IL-1-beta", cyto_map),
    )
    th17_storm_components = (
        resolve_cytokine_perturbation("IL-6", cyto_map),
        resolve_cytokine_perturbation("IL-23", cyto_map),
    )
    dex_pert = SmallMoleculePerturbation(
        drug_name="Dexamethasone",
        canonical_smiles="C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
        concentration_um=1.0,
        mw_da=392.46,
    )
    ruxo_pert = SmallMoleculePerturbation(
        drug_name="Ruxolitinib",
        canonical_smiles="N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1",
        concentration_um=1.0,
        mw_da=306.37,
    )
    deucra_pert = SmallMoleculePerturbation(
        drug_name="Deucravacitinib",
        canonical_smiles="CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC",
        concentration_um=1.0,
        mw_da=425.45,
    )

    discovery_jobs: list[tuple[str, str, str, tuple[str, ...], tuple[float, ...], PureExpressionDecoder, AnyPerturbation, str]] = [
        # Compartment A: Primary Human CD14+ Monocytes under CAR-T CRS Storm (IFN-gamma + TNF-alpha + IL-1beta)
        (
            "crs_storm_untreated_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(components=crs_storm_components),
            "Untreated CAR-T CRS Storm (IFN-gamma + TNF-alpha + IL-1beta) on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_dexamethasone_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(components=(dex_pert, *crs_storm_components)),
            "Dexamethasone (1.0 uM Broad Steroid) + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_ruxolitinib_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(components=(ruxo_pert, *crs_storm_components)),
            "Ruxolitinib (1.0 uM Pan-JAK1/2i) + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_irak4_kd_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("IRAK4", "knockdown", is_genotype_proxy=False), *crs_storm_components)
            ),
            "IRAK4 Knockdown + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_deucravacitinib_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(components=(deucra_pert, *crs_storm_components)),
            "Deucravacitinib (1.0 uM Allosteric TYK2i, 425 Da) + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_pde4b_kd_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("PDE4B", "knockdown", is_genotype_proxy=False), *crs_storm_components)
            ),
            "PDE4B Knockdown + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_ripk1_kd_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("RIPK1", "knockdown", is_genotype_proxy=False), *crs_storm_components)
            ),
            "RIPK1 Knockdown + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_hdac6_kd_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("HDAC6", "knockdown", is_genotype_proxy=False), *crs_storm_components)
            ),
            "HDAC6 Knockdown + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        (
            "crs_acod1_act_mono",
            "parse",
            parse_cid,
            parse_genes,
            parse_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("ACOD1", "activation", is_genotype_proxy=False), *crs_storm_components)
            ),
            "ACOD1 Activation (Endogenous Itaconate) + CRS Storm on Primary Human CD14+ Monocytes",
        ),
        # Compartment B: Zero-Shot Primary Human Treg Cells under Autoimmune Th17 Storm (IL-6 + IL-23)
        (
            "treg_il6_il23_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(components=th17_storm_components),
            "Untreated IL-6 + IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_il2_pos_ctrl",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            resolve_cytokine_perturbation("IL-2", cyto_map),
            "IL-2 Lineage Maintenance Control on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_dexamethasone_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(components=(dex_pert, *th17_storm_components)),
            "Dexamethasone (1.0 uM Broad Steroid) + IL-6/IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_tyk2_kd_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("TYK2", "knockdown", is_genotype_proxy=False), *th17_storm_components)
            ),
            "TYK2 Knockdown + IL-6/IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_stat3_kd_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("STAT3", "knockdown", is_genotype_proxy=False), *th17_storm_components)
            ),
            "STAT3 Knockdown + IL-6/IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_ptpn2_kd_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("PTPN2", "knockdown", is_genotype_proxy=False), *th17_storm_components)
            ),
            "PTPN2 Knockdown + IL-6/IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
        (
            "treg_prdm1_act_storm",
            "parse",
            treg_cid,
            treg_genes,
            treg_c0,
            parse_dec,
            CombinatorialPerturbation(
                components=(GeneticPerturbation("PRDM1", "activation", is_genotype_proxy=False), *th17_storm_components)
            ),
            "PRDM1 (Blimp-1) Activation + IL-6/IL-23 Storm on Zero-Shot Primary Human Treg Cells",
        ),
    ]
    jobs.extend(discovery_jobs)
    discovery_keys = {row[0] for row in discovery_jobs}

    results_payload: dict[str, Any] = {
        "repo": PINNED_CELLGEMMA_REPO,
        "pinned_sha": PINNED_CELLGEMMA_SHA,
        "prereg_sha256": prereg.sha256_digest,
        "gpu_hardware": {
            "device_name": gpu_name,
            "total_vram_mib": gpu_total_mib,
            "weights_vram_mib": weights_vram_mib,
            "peak_vram_mib": weights_vram_mib,
            "dtype": "bfloat16",
            "cpu_offload": False,
        },
        "parse_control_cell_meta": {
            k: v for k, v in real_parse_ctrl.items() if k not in ("genes", "expression")
        },
        "parse_cd4_treg_control_cell_meta": {
            k: v for k, v in real_treg_ctrl.items() if k not in ("genes", "expression")
        },
        "runs": {},
    }
    results_file = out_dir / "real_gpu_results.json"
    if results_file.is_file():
        try:
            prev = json.loads(results_file.read_text(encoding="utf-8"))
            if isinstance(prev.get("runs"), dict):
                results_payload["runs"] = prev["runs"]
                prev_hw = prev.get("gpu_hardware", {})
                if isinstance(prev_hw, dict) and prev_hw.get("peak_vram_mib"):
                    results_payload["gpu_hardware"]["peak_vram_mib"] = max(
                        float(results_payload["gpu_hardware"]["peak_vram_mib"]),
                        float(prev_hw["peak_vram_mib"]),
                    )
                print(
                    f"[Resume] Loaded {len(results_payload['runs'])} completed runs from {results_file}",
                    flush=True,
                )
        except Exception as exc:
            print(f"[Resume] Warning: could not parse existing {results_file}: {exc}", flush=True)

    for job_idx, (run_key, dec_key, cid, genes, ctrl_expr, dec, pert, label) in enumerate(jobs, start=1):
        if run_key in results_payload["runs"]:
            print(f"[{job_idx}/{len(jobs)}] Skipping already-completed {run_key}", flush=True)
            continue
        t_p = time.time()
        bundle = build_prompt_bundle(
            decoder_key=dec_key,
            cell_identifier=cid,
            perturbation=pert,
            genes=genes,
            control_expr=ctrl_expr,
            mean_deltas_upper=dec.mean_deltas_upper,
            kg_index=kg_index,
            gene_vocab=gene_vocab,
        )
        torch.manual_seed(20261213)
        torch.cuda.manual_seed_all(20261213)
        torch.cuda.reset_peak_memory_stats(0)

        enc = tokenizer(
            bundle.wrapped_wire_prompt,
            return_tensors="pt",
            add_special_tokens=False,
        ).to("cuda:0")
        prompt_tok_len = int(enc["input_ids"].shape[1])

        max_toks_for_job = 1536 if run_key in discovery_keys else 4096
        with torch.no_grad():
            gen_ids = lm.generate(
                **enc,
                max_new_tokens=max_toks_for_job,
                do_sample=True,
                temperature=0.7,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        new_ids = gen_ids[0, prompt_tok_len:]
        gen_tok_len = int(new_ids.shape[0])
        raw_text = tokenizer.decode(new_ids, skip_special_tokens=True).strip()
        elapsed_s = round(time.time() - t_p, 2)
        peak_mib = round(torch.cuda.max_memory_allocated(0) / (1024 ** 2), 1)
        results_payload["gpu_hardware"]["peak_vram_mib"] = max(
            float(results_payload["gpu_hardware"]["peak_vram_mib"]),
            peak_mib,
        )

        print(
            f"[{job_idx}/{len(jobs)}] {run_key}: prompt_toks={prompt_tok_len}, gen_toks={gen_tok_len}, "
            f"time={elapsed_s}s, peak_vram={peak_mib} MiB | head={raw_text[:140]!r}",
            flush=True,
        )
        malformed: list[str] = []
        try:
            res_pred = parse_residual_sequence(
                raw_text,
                set(genes),
                allow_empty=True,
                is_synthetic_fixture=False,
            )
        except MalformedResidualTokenError:
            clean_toks: list[str] = []
            for tok in raw_text.split():
                if len(tok) > 1 and tok[0] in ("+", "-"):
                    clean_toks.append(tok)
                else:
                    malformed.append(tok)
            res_pred = parse_residual_sequence(
                " ".join(clean_toks),
                set(genes),
                allow_empty=True,
                is_synthetic_fixture=False,
            )

        decoded = dec.reconstruct(res_pred, genes, ctrl_expr, max_trace_samples=24)
        sep_summary: dict[str, float] | None = None
        try:
            sep = evaluate_separation(decoded, prereg)
            sep_summary = {
                "ifn_score": round(sep.ifn_score, 6),
                "humoral_score": round(sep.humoral_score, 6),
                "apc_score": round(sep.apc_score, 6),
                "inflammasome_score": round(sep.inflammasome_score, 6),
                "separation_index_cellular": round(sep.separation_index_cellular, 6),
            }
        except KeyError as exc:
            print(f"[{job_idx}/{len(jobs)}] Panel subset N/A for {dec_key} vocab ({exc})", flush=True)

        compartment_tag = (
            "cd4_treg"
            if run_key.startswith("treg_")
            else ("monocytes" if dec_key == "parse" else dec_key)
        )
        results_payload["runs"][run_key] = {
            "run_key": run_key,
            "compartment": compartment_tag,
            "label": label,
            "decoder_key": dec_key,
            "cell_identifier": cid,
            "prompt_sha256": bundle.sha256_digest,
            "prompt_token_count": prompt_tok_len,
            "generated_token_count": gen_tok_len,
            "latency_seconds": elapsed_s,
            "peak_vram_mib": peak_mib,
            "raw_residual_text": raw_text,
            "malformed_tokens": malformed,
            "up_genes": list(res_pred.up_genes),
            "down_genes": list(res_pred.down_genes),
            "dropped_unknown_genes": list(res_pred.dropped_unknown_genes),
            "duplicate_genes": list(res_pred.duplicate_genes),
            "separation_summary": sep_summary,
        }
        results_file.write_text(json.dumps(results_payload, indent=2), encoding="utf-8")

    results_payload["total_wall_seconds"] = round(time.time() - t_start, 2)
    results_file.write_text(json.dumps(results_payload, indent=2), encoding="utf-8")
    print(f"[DONE] Completed all {len(jobs)} live GPU runs in {results_payload['total_wall_seconds']}s!", flush=True)


if __name__ == "__main__":
    main()
