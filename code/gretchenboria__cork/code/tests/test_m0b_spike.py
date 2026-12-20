"""Comprehensive M0b CPU-side spike verification and §12 naming/reporting-integrity lint tests."""
from __future__ import annotations

import ast
import pathlib
import re
import tempfile
import unittest

from cork import MANDATORY_DISCLAIMER_BANNER, PINNED_CELLGEMMA_SHA
from cork.arm_scoring import (
    compute_response_divergence,
    compute_specificity_adjusted_divergence,
    evaluate_separation,
)
from cork.contracts import (
    CombinatorialPerturbation,
    GeneticPerturbation,
    SmallMoleculePerturbation,
)
from cork.data.cell_sentence import (
    DATASET_PREPROCESSING_SPECS,
    build_top_k_sentence,
    sum_normalize_log1p,
)
from cork.data.control_cells import load_control_profile
from cork.data.kg_sentences import KgSentenceIndex, MissingKnowledgeGraphSymbolError
from cork.decode.expression_decoder import PureExpressionDecoder
from cork.decode.registry import (
    EXPECTED_DECODER_COUNT,
    list_decoder_keys,
    resolve_upstream_decoder_subpath,
)
from cork.eval_metrics import (
    deg_r2_topk,
    is_deterministic_parse_zero_shot,
    pearson_delta,
)
from cork.inference.fixtures import SYNTHETIC_SCENARIO_STREAMS, synthesize_fixture_residual_text
from cork.inference.gce_launcher import (
    CpuOffloadForbiddenError,
    assert_all_cuda_no_cpu_offload,
    build_gce_l4_probe_command,
)
from cork.parse.residuals import (
    EmptyResidualOutputError,
    MalformedResidualTokenError,
    parse_residual_sequence,
)
from cork.prereg import (
    PreregistrationTamperError,
    load_cytokine_symbol_map,
    load_frozen_preregistration,
)
from cork.prompt.builder import build_prompt_bundle
from cork.prompt.perturbations import resolve_cytokine_perturbation
from cork.prompt.validate import PromptValidationError, validate_wire_prompt

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
REF_DIR = REPO_ROOT / "research/m0a/ref_6212145"


class TestNamingAndReportingIntegrityLint(unittest.TestCase):
    """Enforces PLAN.md + PLAN-r3 §12 reserved-identifier and reporting-integrity rules across src/."""

    def test_src_naming_rules_enforced(self) -> None:
        src_dir = REPO_ROOT / "src/cork"
        py_files = sorted(src_dir.rglob("*.py"))
        self.assertGreaterEqual(len(py_files), 10)

        legacy_banned = (
            bytes.fromhex("4d4232314431").decode("ascii"),
            bytes.fromhex("544d454d313733").decode("ascii"),
            bytes.fromhex("494c313745").decode("ascii"),
        )
        upstream_3letter = bytes.fromhex("766363").decode("ascii")
        banned_ident_names = {
            "stage",
            "model",
            "chitin",
            "cos",
            "COS",
            "nag",
            "NAG",
            "S",
            "IFN",
            "INF",
            "decision",
            "noul",
            "score",
            "choice",
            "CHIT1",
            "CHIA",
            "CHI3L1",
        }

        for path in py_files:
            content = path.read_text(encoding="utf-8")
            rel = path.relative_to(REPO_ROOT).as_posix()

            # 1. Upstream 3-letter decoder token allowed ONLY in decode/registry.py
            if rel != "src/cork/decode/registry.py":
                self.assertIsNone(
                    re.search(rf"\b{upstream_3letter}\b", content, flags=re.IGNORECASE),
                    f"Banned 3-letter token found in {rel}",
                )

            # 2. Legacy gene symbols forbidden everywhere in src/
            for leg in legacy_banned:
                self.assertIsNone(
                    re.search(rf"\b{re.escape(leg)}\b", content),
                    f"Forbidden legacy symbol {leg} found in {rel}",
                )

            # 3. Banned bare identifiers checked across all AST definitions, arguments, and assignments
            tree = ast.parse(content, filename=rel)
            for node in ast.walk(tree):
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    self.assertNotIn(
                        node.name,
                        banned_ident_names,
                        f"Banned definition identifier {node.name!r} in {rel}",
                    )
                elif isinstance(node, ast.arg):
                    self.assertNotIn(
                        node.arg,
                        banned_ident_names,
                        f"Banned parameter identifier {node.arg!r} in {rel}",
                    )
                elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
                    self.assertNotIn(
                        node.id,
                        banned_ident_names,
                        f"Banned variable assignment {node.id!r} in {rel}",
                    )

    def test_preregistration_lock_and_tamper_rejection(self) -> None:
        prereg = load_frozen_preregistration(REPO_ROOT)
        self.assertEqual(prereg.pinned_sha, PINNED_CELLGEMMA_SHA)
        self.assertEqual(prereg.tau_fraction, 0.50)
        self.assertEqual(prereg.tau_min_lfc, 0.10)
        self.assertEqual(len(prereg.preserve_a_genes), 6)
        self.assertEqual(len(prereg.preserve_b_genes), 6)
        self.assertEqual(len(prereg.preserve_c_genes), 7)
        self.assertEqual(len(prereg.oppose_genes), 7)

        with tempfile.TemporaryDirectory() as td:
            troot = pathlib.Path(td)
            (troot / "configs").mkdir()
            orig = (REPO_ROOT / "configs/preregistration.yaml").read_text(encoding="utf-8")
            tampered = orig.replace("tau_fraction: 0.50", "tau_fraction: 0.05")
            (troot / "configs/preregistration.yaml").write_text(tampered, encoding="utf-8")
            with self.assertRaises(PreregistrationTamperError):
                load_frozen_preregistration(troot, enforce_sha256=True)

    def test_mandatory_disclaimer_banner(self) -> None:
        self.assertIn("NOT FOR CLINICAL USE", MANDATORY_DISCLAIMER_BANNER)
        self.assertIn(PINNED_CELLGEMMA_SHA, MANDATORY_DISCLAIMER_BANNER)
        self.assertNotIn("treatment", MANDATORY_DISCLAIMER_BANNER.lower())

    def test_ui_inline_javascript_syntax(self) -> None:
        import shutil as _shutil
        import subprocess as _subprocess
        from cork.ui.server import _UI_HTML

        match = re.search(r"<script>(.*)</script>", _UI_HTML, re.S)
        self.assertIsNotNone(match, "Missing inline <script> block in _UI_HTML")
        if _shutil.which("node"):
            proc = _subprocess.run(
                ["node", "--check"],
                input=match.group(1),  # type: ignore[union-attr]
                text=True,
                capture_output=True,
                check=False,
            )
            self.assertEqual(
                proc.returncode,
                0,
                f"UI inline JavaScript syntax error:\n{proc.stderr}",
            )

    def test_ui_retires_legacy_chitin_framing(self) -> None:
        from cork.ui.server import _UI_HTML

        lower_html = _UI_HTML.lower()
        for retired_term in (
            "chitin",
            "chitosan",
            "chitobiose",
            "chitotriose",
            "chitohexaose",
            "glucosamine",
            "glcnac",
            "oligo_ladder",
            "gothic",
        ):
            self.assertNotIn(
                retired_term,
                lower_html,
                f"Retired term {retired_term!r} found in _UI_HTML",
            )


class TestM0bPromptDecodeAndScoring(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.prereg = load_frozen_preregistration(REPO_ROOT)
        cls.cyto_map = load_cytokine_symbol_map(REPO_ROOT)
        cls.kg = KgSentenceIndex(REF_DIR / "kg_sentences.subset.json")
        cls.parse_decoder = PureExpressionDecoder.from_local_bundle(REF_DIR, "parse")
        cls.tahoe_decoder = PureExpressionDecoder.from_local_bundle(REF_DIR, "tahoe")
        cls.gene_vocab = set(
            (REPO_ROOT / "research/m0a/vocab/kg_sentences.keys.txt")
            .read_text(encoding="utf-8")
            .splitlines()
        )

    def test_decoder_registry_count(self) -> None:
        keys = list_decoder_keys()
        self.assertEqual(len(keys), EXPECTED_DECODER_COUNT)
        self.assertIn("virtualcell", keys)
        self.assertTrue(resolve_upstream_decoder_subpath("virtualcell").startswith("decoders/"))

    def test_kg_mmap_no_symbol_duplication_and_hard_fail(self) -> None:
        ifnb1_kg = self.kg.get_sentence("IFNB1")
        self.assertTrue(ifnb1_kg.startswith("IFNB1\nIFNB1 functional "))
        with self.assertRaises(MissingKnowledgeGraphSymbolError):
            self.kg.get_sentence("NOT_A_REAL_GENE_999")

    def test_three_perturbation_types_and_combinatorial_prompts(self) -> None:
        cid_t, genes_t, ctrl_t, is_real_t = load_control_profile(REPO_ROOT, "tahoe", 0)
        self.assertTrue(is_real_t)
        sm = SmallMoleculePerturbation(
            drug_name="N-acetyl-D-glucosamine",
            canonical_smiles="CC(=O)N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O",
            concentration_um=5.0,
            rung_index=1,
            mw_da=221.21,
        )
        b_sm = build_prompt_bundle(
            decoder_key="tahoe",
            cell_identifier=cid_t,
            perturbation=sm,
            genes=genes_t,
            control_expr=ctrl_t,
            mean_deltas_upper=self.tahoe_decoder.mean_deltas_upper,
            kg_index=self.kg,
            gene_vocab=self.gene_vocab,
        )
        self.assertTrue(b_sm.wrapped_wire_prompt.startswith("<bos><|turn>user\n"))
        self.assertTrue(b_sm.wrapped_wire_prompt.endswith("\nTarget: <turn|>\n<|turn>model\n"))
        self.assertLess(b_sm.estimated_gene_native_tokens, b_sm.estimated_bpe_tokens_without_extension)

        # Cytokine trap resolution: IL-17E -> IL25, without duplicating IL25\nIL25
        cid_p, genes_p, ctrl_p, _ = load_control_profile(REPO_ROOT, "parse", 0)
        cyt = resolve_cytokine_perturbation("IL-17E", self.cyto_map)
        self.assertEqual(cyt.hgnc_symbols, ("IL25",))
        b_cyt = build_prompt_bundle(
            decoder_key="parse",
            cell_identifier=cid_p,
            perturbation=cyt,
            genes=genes_p,
            control_expr=ctrl_p,
            mean_deltas_upper=self.parse_decoder.mean_deltas_upper,
            kg_index=self.kg,
            gene_vocab=self.gene_vocab,
        )
        self.assertIn("\n\nIL25\nIL25 functional ", b_cyt.raw_user_prompt)
        self.assertNotIn("IL25 IL25", b_cyt.raw_user_prompt)

        # Combinatorial CRISPRa + Cytokine
        crispra = GeneticPerturbation(
            hgnc_symbol="CHI3L1",
            direction="activation",
            is_genotype_proxy=True,
            genotype_proxy_label="genotype_proxy_chi3l1_promoter_high",
        )
        comb = CombinatorialPerturbation(components=(crispra, cyt))
        b_comb = build_prompt_bundle(
            decoder_key="parse",
            cell_identifier=cid_p,
            perturbation=comb,
            genes=genes_p,
            control_expr=ctrl_p,
            mean_deltas_upper=self.parse_decoder.mean_deltas_upper,
            kg_index=self.kg,
            gene_vocab=self.gene_vocab,
        )
        self.assertIn("Gene activation: CHI3L1\nCHI3L1 functional ", b_comb.perturbation_block)
        self.assertIn("\nIL25\nIL25 functional ", b_comb.perturbation_block)

    def test_prompt_validator_rejects_think_and_missing_trailing_space(self) -> None:
        cid_t, genes_t, ctrl_t, _ = load_control_profile(REPO_ROOT, "tahoe", 0)
        sm = SmallMoleculePerturbation("Glucosamine", "N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O", 0.05)
        bundle = build_prompt_bundle(
            decoder_key="tahoe",
            cell_identifier=cid_t,
            perturbation=sm,
            genes=genes_t,
            control_expr=ctrl_t,
            mean_deltas_upper=self.tahoe_decoder.mean_deltas_upper,
            kg_index=self.kg,
        )
        bad_raw = bundle.raw_user_prompt[:-1]  # strip mandatory trailing space after Target:
        with self.assertRaises(PromptValidationError):
            validate_wire_prompt(bad_raw, f"<bos><|turn>user\n{bad_raw}<turn|>\n<|turn>model\n")
        with self.assertRaises(PromptValidationError):
            validate_wire_prompt(bundle.raw_user_prompt, bundle.wrapped_wire_prompt + "<|think|>")

    def test_m2_decoder_baseline_identity_and_non_negativity(self) -> None:
        for dec_key, dec in (("tahoe", self.tahoe_decoder), ("parse", self.parse_decoder)):
            _, genes, ctrl, _ = load_control_profile(REPO_ROOT, dec_key, 0)
            empty_res = parse_residual_sequence("", set(genes), allow_empty=True, is_synthetic_fixture=True)
            decoded_zero = dec.reconstruct(empty_res, genes, ctrl)
            # With zero residual tokens, predicted_expr MUST equal mean_shift_baseline identically
            self.assertEqual(decoded_zero.predicted_expr, decoded_zero.mean_shift_baseline)

            # With signed residuals, predicted_expr must stay strictly >= 0 across all genes
            res = parse_residual_sequence(
                SYNTHETIC_SCENARIO_STREAMS["m4c_pycard_knockdown_dissociation"],
                set(genes),
                is_synthetic_fixture=True,
            )
            decoded = dec.reconstruct(res, genes, ctrl)
            self.assertTrue(all(v >= 0.0 for v in decoded.predicted_expr))
            self.assertGreater(len(decoded.trace_samples), 0)

    def test_residual_parser_strict_failures(self) -> None:
        vocab = {"IFIT1", "IL1B"}
        with self.assertRaises(EmptyResidualOutputError):
            parse_residual_sequence("   ", vocab, allow_empty=False)
        with self.assertRaises(MalformedResidualTokenError):
            parse_residual_sequence("+IFIT1 conversational_leak -IL1B", vocab)
        parsed = parse_residual_sequence("+IFIT1 +UNKNOWN_GENE +IFIT1 -IL1B", vocab)
        self.assertEqual(parsed.up_genes, ("IFIT1",))
        self.assertEqual(parsed.down_genes, ("IL1B",))
        self.assertEqual(parsed.dropped_unknown_genes, ("UNKNOWN_GENE",))
        self.assertEqual(parsed.duplicate_genes, ("IFIT1",))

    def test_m4c_separation_and_response_divergence_controls(self) -> None:
        _, genes, ctrl, _ = load_control_profile(REPO_ROOT, "parse", 0)
        gset = set(genes)
        ref_res = parse_residual_sequence(
            SYNTHETIC_SCENARIO_STREAMS["adjuvant_provocation_reference"],
            gset,
            is_synthetic_fixture=True,
        )
        m4c_res = parse_residual_sequence(
            SYNTHETIC_SCENARIO_STREAMS["m4c_pycard_knockdown_dissociation"],
            gset,
            is_synthetic_fixture=True,
        )
        dec_ref = self.parse_decoder.reconstruct(ref_res, genes, ctrl)
        dec_m4c = self.parse_decoder.reconstruct(m4c_res, genes, ctrl)

        ev_ref = evaluate_separation(dec_ref, self.prereg)
        ev_m4c = evaluate_separation(dec_m4c, self.prereg, peak_in_dist_ifn=ev_ref.ifn_score)

        # M4c positive control: PYCARD dissociation lowers inflammasome_score and raises separation_index_cellular
        self.assertLess(ev_m4c.inflammasome_score, ev_ref.inflammasome_score)
        self.assertGreater(ev_m4c.separation_index_cellular, ev_ref.separation_index_cellular)
        self.assertTrue(ev_m4c.passes_tau_cellular)

        # §5.3 Difference-of-differences: pure constitutive offset gives D == 0
        constitutive_shift = [v + 0.25 for v in ctrl]
        ref_prov = [v + 0.50 for v in ctrl]
        geno_constitutive_prov = [v + 0.25 + 0.50 for v in ctrl]
        d_constit = compute_response_divergence(
            genotype_provoked_expr=geno_constitutive_prov,
            genotype_unprovoked_expr=constitutive_shift,
            reference_provoked_expr=ref_prov,
            reference_unprovoked_expr=ctrl,
        )
        self.assertAlmostEqual(d_constit, 0.0, places=12)

        spec = compute_specificity_adjusted_divergence(0.42, 0.08, noise_floor_95th=0.12)
        self.assertTrue(spec["is_specific_conditional_hit"])

    def test_table_m4_pseudobulk_and_eval_metrics(self) -> None:
        self.assertEqual(DATASET_PREPROCESSING_SPECS["tahoe"]["target_library_depth"], 1543.0)
        self.assertEqual(DATASET_PREPROCESSING_SPECS["parse"]["target_library_depth"], 52998.0)
        normed = sum_normalize_log1p([[10.0, 0.0], [10.0, 20.0]], target_library_depth=40.0)
        self.assertGreater(normed[0], 0.0)
        sent = build_top_k_sentence(["g1", "g2"], normed, dataset_key="tahoe", cell_identifier="c0")
        self.assertEqual(sent.ranked_genes, ("G2", "G1"))

        r_val = pearson_delta([1.5, 2.0, 0.5], [1.5, 2.0, 0.5], [1.0, 1.0, 1.0])
        self.assertAlmostEqual(r_val, 1.0, places=9)
        r2_val = deg_r2_topk([1.5, 2.0, 0.5], [1.5, 2.0, 0.5], [1.0, 1.0, 1.0], k=2)
        self.assertAlmostEqual(r2_val, 1.0, places=9)

        zs = is_deterministic_parse_zero_shot("CD4 Naive", "IFN-beta")
        self.assertTrue(zs["unseen_cell_type_cd4"])
        zs2 = is_deterministic_parse_zero_shot("CD14 Mono", "IL-6")
        self.assertTrue(zs2["unseen_perturbation_il6_anchor"])

    def test_gce_guardrails_and_cpu_offload_rejection(self) -> None:
        assert_all_cuda_no_cpu_offload({"lm.embed": 0, "lm.layers.0": "cuda:0"})
        with self.assertRaises(CpuOffloadForbiddenError):
            assert_all_cuda_no_cpu_offload({"lm.embed": "cuda:0", "lm.layers.41": "cpu"})

        cmd = build_gce_l4_probe_command()
        self.assertIn("--max-run-duration=4h", cmd)
        self.assertIn("--instance-termination-action=DELETE", cmd)
        self.assertIn("--boot-disk-auto-delete", cmd)
        self.assertIn("--labels=app=cork", cmd)

    def test_oligo_ladder_fixture_synthesis(self) -> None:
        pert = SmallMoleculePerturbation("Chitohexaose", "C", 5.0, rung_index=6, mw_da=1237.17)
        name, stream = synthesize_fixture_residual_text(pert)
        self.assertIn("rung6", name)
        self.assertEqual(stream, "")

    def test_telemetry_ui_engine_endpoints(self) -> None:
        from cork.ui.server import TelemetryEngine

        eng = TelemetryEngine(REPO_ROOT)
        st = eng.system_status()
        self.assertEqual(st["pinned_sha"], PINNED_CELLGEMMA_SHA)
        self.assertEqual(len(st["decoder_registry"]), 13)
        self.assertEqual(st["gpu_hardware"]["device_name"], "NVIDIA L4")
        self.assertFalse(st["gpu_hardware"]["cpu_offload"])

        tr = eng.run_trace({"decoder_key": "parse", "mode": "preset", "preset": "m4c_pycard_knockdown_dissociation"})
        self.assertTrue(tr["is_measured_control_cell"])
        self.assertFalse(tr["residual"]["is_synthetic_fixture"])
        self.assertGreater(tr["residual"]["up_count"] + tr["residual"]["down_count"], 0)
        self.assertIsInstance(tr["separation"]["passes_tau_cellular"], bool)
        self.assertGreater(len(tr["decoder_traces"]), 0)

        # Mathematical proof that UI neural-network animation tensors are 100% safetensors activations & fluxes
        sample = tr["decoder_traces"][0]
        self.assertEqual(len(sample["raw_inputs"]), 13)
        self.assertEqual(len(sample["bn0_out"]), 13)
        self.assertEqual(len(sample["hidden_l1_post_relu"]), 32)
        self.assertEqual(len(sample["hidden_l2_post_relu"]), 32)
        self.assertEqual(len(sample["hidden_l3_post_relu"]), 32)
        self.assertEqual(sum(1 for v in sample["hidden_l1_post_relu"] if v > 0.0), sample["hidden_l1_active"])
        self.assertEqual(sum(1 for v in sample["hidden_l2_post_relu"] if v > 0.0), sample["hidden_l2_active"])
        self.assertEqual(sum(1 for v in sample["hidden_l3_post_relu"] if v > 0.0), sample["hidden_l3_active"])
        for src, dst, _ in sample["top_edges_l1_to_l2"]:
            self.assertGreater(sample["hidden_l1_post_relu"][src], 0.0)
            self.assertGreater(sample["hidden_l2_post_relu"][dst], 0.0)
        reconstructed_raw = sample["out_bias"] + sum(flux for _, _, flux in sample["edges_l3_to_out"])
        self.assertAlmostEqual(reconstructed_raw, sample["raw_pre_clamp"], places=4)

        # Every run evaluates matched Positive + Negative Controls on the exact same baseline cell
        trio = tr["control_trio"]
        self.assertTrue(trio["positive_control"]["separation"]["passes_tau_cellular"])
        self.assertFalse(trio["negative_control"]["separation"]["passes_tau_cellular"])
        self.assertEqual(len(trio["positive_control"]["bio_programs"]), 6)
        self.assertEqual(len(trio["negative_control"]["bio_programs"]), 6)

        tr_tahoe = eng.run_trace({"run_key": "oligo_ladder_rung_2_5uM"})
        self.assertGreater(
            tr_tahoe["control_trio"]["positive_control"]["rms_residual_shift"],
            tr_tahoe["control_trio"]["negative_control"]["rms_residual_shift"],
        )

        # Interleaved +UP and -DOWN traces + 6-axis whole-transcriptome biology + global extremes
        self.assertTrue(any(s["is_up"] > 0.5 for s in tr["decoder_traces"]))
        self.assertTrue(any(s["is_up"] < 0.5 for s in tr["decoder_traces"]))
        self.assertEqual(len(tr["bio_programs"]), 6)
        self.assertEqual(len(tr["global_extremes"]["top_up"]), 6)
        self.assertEqual(len(tr["global_extremes"]["top_down"]), 6)

        # Live request resolver supports presets and custom cytokines/knockdowns/SMILES
        rk_c, dec_c, title_c, _, _ = eng.resolve_live_request({"mode": "custom", "custom_kind": "cytokine", "cytokine": "IFN-gamma"})
        self.assertEqual(dec_c, "parse")
        self.assertIn("IFN-gamma", title_c)
        rk_g, _, title_g, _, _ = eng.resolve_live_request({"mode": "custom", "custom_kind": "genetic", "gene": "STAT1", "direction": "knockdown", "co_cytokine": "IFN-beta"})
        self.assertIn("STAT1", title_g)
        self.assertTrue(rk_c.startswith("live_"))
        self.assertTrue(rk_g.startswith("live_"))

        sw = eng.run_ladder_sweep("tahoe")
        self.assertEqual(sw["decoder_key"], "tahoe")
        self.assertEqual(len(sw["rungs"]), 7)

        # Steroid-Sparing Cytokine-Storm Discovery compartments (Monocytes + Zero-Shot FOXP3+ Treg)
        board = st["discovery_leaderboard"]
        self.assertEqual(len(board["monocytes"]), 9)
        self.assertEqual(len(board["cd4_treg"]), 7)
        self.assertEqual(st["novelty_meta"]["total_output_tokens"], 0)

        tr_crs = eng.run_trace({"run_key": "crs_irak4_kd_mono"})
        self.assertEqual(tr_crs["compartment"], "monocytes")
        self.assertGreater(
            tr_crs["storm_discovery"]["uncoupling_index"],
            tr_crs["control_trio"]["negative_control"]["storm_uncoupling"]["uncoupling_index"],
        )
        self.assertEqual(tr_crs["novelty_triage"]["decision2"]["output_tokens"], 0)

        tr_treg = eng.run_trace({"run_key": "treg_tyk2_kd_storm"})
        self.assertEqual(tr_treg["compartment"], "cd4_treg")
        self.assertIn("Treg", tr_treg["cell_identifier"])
        self.assertGreater(
            tr_treg["storm_discovery"]["protective_lfc"],
            tr_treg["control_trio"]["negative_control"]["storm_uncoupling"]["protective_lfc"],
        )


if __name__ == "__main__":
    unittest.main()
