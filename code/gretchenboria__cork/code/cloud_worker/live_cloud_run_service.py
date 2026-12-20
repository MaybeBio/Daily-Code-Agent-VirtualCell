"""Scale-to-zero Cloud Run NVIDIA L4 GPU web service with live token-by-token CellGemma streaming.

Architecture:
1. Binds HTTP server on 0.0.0.0:$PORT immediately (<3s) serving the 16 completed L4 runs from
   /mnt/runs/real_m0b_m2_6212145/real_gpu_results.json so cold starts never block the UI.
2. Warms google/cellgemma-e4b (SHA 6212145e0131d3744171739ea5232afc6aaa7c76) in bfloat16 on
   cuda:0 (NVIDIA L4, 0 CPU offload) in a background daemon thread from /mnt/weights.
3. Streams live GPU tokens via Server-Sent Events (/api/stream_live) and runs exact float32
   model.safetensors ExpressionDecoder traces + 26-gene panel reconstruction as each +GENE/-GENE
   token completes on cuda:0.
"""
from __future__ import annotations

from dataclasses import asdict
import json
import os
import pathlib
import queue
import shutil
import threading
import time
from typing import Any, Iterator, Mapping

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer, StoppingCriteria, StoppingCriteriaList

from cork.arm_scoring import evaluate_separation
from cork.data.cell_sentence import compute_mean_shift_baseline
from cork.decode.expression_decoder import MEAN_GLOBAL_TASK_ONE_HOT, PureExpressionDecoder
from cork.decode.registry import resolve_upstream_decoder_subpath
from cork.inference.gce_launcher import assert_all_cuda_no_cpu_offload
from cork.parse.residuals import parse_residual_sequence
from cork.prereg import FrozenPreregistration
from cork.prompt.builder import build_prompt_bundle
from cork.ui.server import (
    TelemetryEngine,
    create_server,
    fast_bio_programs_incremental,
    fast_storm_uncoupling_incremental,
)

WEIGHTS_MNT = pathlib.Path(os.environ.get("CORK_WEIGHTS_MNT", "/mnt/weights"))
RUNS_MNT = pathlib.Path(os.environ.get("CORK_RUNS_MNT", "/mnt/runs"))
BUNDLE_ROOT = pathlib.Path(os.environ.get("CORK_SERVICE_BUNDLE", "/mnt/runs/service_bundle"))


class TokenIdQueueStreamer:
    """Zero-tearing token ID streamer pushed directly by transformers generate() on cuda:0."""

    def __init__(self, out_queue: queue.Queue[int | None]) -> None:
        self._q = out_queue
        self._seen_prompt = False

    def put(self, value: torch.Tensor) -> None:
        if not self._seen_prompt:
            self._seen_prompt = True
            return
        flat = value.detach().cpu().view(-1).tolist()
        for tid in flat:
            self._q.put(int(tid))

    def end(self) -> None:
        self._q.put(None)


class EventStoppingCriteria(StoppingCriteria):
    """Halts cuda:0 generation on the next token if the client clicks Stop or closes SSE."""

    def __init__(self, stop_event: threading.Event) -> None:
        super().__init__()
        self._stop = stop_event

    def __call__(self, input_ids: torch.LongTensor, scores: torch.FloatTensor, **kwargs: Any) -> bool:
        return self._stop.is_set()


def _fast_panel_separation(
    *,
    dec: PureExpressionDecoder,
    prereg: FrozenPreregistration,
    gene_to_idx: Mapping[str, int],
    baseline: tuple[float, ...],
    ctrl_expr: tuple[float, ...],
    up_ranks: Mapping[str, int],
    down_ranks: Mapping[str, int],
    n_up: float,
    n_down: float,
    tau_cellular: float,
    tau_humoral: float,
    tau_apc: float,
) -> dict[str, object]:
    """Exact <0.5ms live panel reconstruction across the 26 pre-registered panel genes."""
    panel_groups = (
        ("preserve_a_cellular", prereg.preserve_a_genes),
        ("preserve_b_humoral", prereg.preserve_b_genes),
        ("preserve_c_apc", prereg.preserve_c_genes),
        ("oppose_reactogenic", prereg.oppose_genes),
    )
    per_panel: dict[str, dict[str, float]] = {}
    means: dict[str, float] = {}
    for pname, g_tuple in panel_groups:
        g_lfcs: dict[str, float] = {}
        acc = 0.0
        used = 0
        for sym in g_tuple:
            idx = gene_to_idx.get(sym)
            if idx is None:
                continue
            b_val = baseline[idx]
            if sym in up_ranks:
                feats = (1.0, float(up_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
                delta, _, _, _ = dec.forward_single(feats, b_val)
            elif sym in down_ranks:
                feats = (0.0, float(down_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
                delta, _, _, _ = dec.forward_single(feats, b_val)
            else:
                delta = 0.0
            lfc = (b_val + delta) - ctrl_expr[idx]
            g_lfcs[sym] = round(lfc, 6)
            acc += lfc
            used += 1
        per_panel[pname] = g_lfcs
        means[pname] = (acc / used) if used > 0 else 0.0

    ifn_v = means["preserve_a_cellular"]
    hum_v = means["preserve_b_humoral"]
    apc_v = means["preserve_c_apc"]
    inf_v = means["oppose_reactogenic"]
    return {
        "ifn_score": ifn_v,
        "humoral_score": hum_v,
        "apc_score": apc_v,
        "inflammasome_score": inf_v,
        "separation_index_cellular": ifn_v - inf_v,
        "separation_index_humoral": hum_v - inf_v,
        "tau_cellular": tau_cellular,
        "tau_humoral": tau_humoral,
        "tau_apc": tau_apc,
        "passes_tau_cellular": ifn_v >= tau_cellular,
        "passes_tau_humoral": hum_v >= tau_humoral,
        "passes_tau_apc": apc_v >= tau_apc,
        "per_panel_gene_lfcs": per_panel,
    }


class LiveCellGemmaGpuStreamer:
    """Manages background NVIDIA L4 model warmup and thread-safe token-by-token SSE generation."""

    def __init__(self, gcs_model_dir: pathlib.Path) -> None:
        self.gcs_model_dir = gcs_model_dir
        self._phase = "warming"
        self._warm_t0 = time.time()
        self._load_seconds = 0.0
        self._error_msg = ""
        self._device_name = "NVIDIA L4"
        self._total_vram_mib = 0.0
        self._weights_vram_mib = 0.0

        self._tokenizer: Any = None
        self._lm: Any = None
        self._eos_ids: list[int] = []
        self._infer_lock = threading.Lock()

    def start_background_warmup(self) -> None:
        t = threading.Thread(target=self._warmup_worker, name="l4-warmup", daemon=True)
        t.start()

    def _warmup_worker(self) -> None:
        try:
            if not torch.cuda.is_available():
                self._phase = "error"
                self._error_msg = "CUDA GPU not detected in container"
                return
            self._device_name = torch.cuda.get_device_name(0)
            self._total_vram_mib = round(
                torch.cuda.get_device_properties(0).total_memory / (1024 ** 2), 1
            )
            print(
                f"[LiveL4] Warming google/cellgemma-e4b on {self._device_name} ({self._total_vram_mib} MiB)...",
                flush=True,
            )
            os.environ["HF_HUB_OFFLINE"] = "1"
            os.environ["TRANSFORMERS_OFFLINE"] = "1"
            tok = AutoTokenizer.from_pretrained(str(self.gcs_model_dir), local_files_only=True)
            lm = AutoModelForCausalLM.from_pretrained(
                str(self.gcs_model_dir),
                dtype=torch.bfloat16,
                device_map={"": 0},
                low_cpu_mem_usage=True,
                local_files_only=True,
                use_kernels=False,
            ).eval()
            assert_all_cuda_no_cpu_offload(getattr(lm, "hf_device_map", {"": 0}))
            eot_id = tok.convert_tokens_to_ids("<turn|>")
            self._eos_ids = [eid for eid in (tok.eos_token_id, eot_id) if eid is not None]
            self._tokenizer = tok
            self._lm = lm
            self._weights_vram_mib = round(torch.cuda.memory_allocated(0) / (1024 ** 2), 1)
            self._load_seconds = round(time.time() - self._warm_t0, 1)
            self._phase = "ready"
            print(
                f"[LiveL4] READY in {self._load_seconds}s | Weights VRAM = {self._weights_vram_mib} MiB",
                flush=True,
            )
        except Exception as exc:
            self._phase = "error"
            self._error_msg = str(exc)
            print(f"[LiveL4] Warmup failed: {exc}", flush=True)

    def gpu_status(self) -> dict[str, object]:
        phase = self._phase
        if phase == "ready" and self._infer_lock.locked():
            phase = "streaming"
        return {
            "available": True,
            "phase": phase,
            "device_name": self._device_name,
            "total_vram_mib": self._total_vram_mib,
            "weights_vram_mib": self._weights_vram_mib,
            "elapsed_s": round(time.time() - self._warm_t0, 1) if self._phase == "warming" else self._load_seconds,
            "message": self._error_msg or phase,
        }

    def stream_live_run(
        self,
        engine: TelemetryEngine,
        query_params: Mapping[str, str],
        stop_event: threading.Event,
    ) -> Iterator[dict[str, object]]:
        if self._phase == "warming":
            yield {
                "type": "error",
                "error": f"L4 GPU is still loading 14.7 GiB weights ({round(time.time() - self._warm_t0)}s elapsed). Retry once green.",
            }
            return
        if self._phase != "ready" or self._lm is None or self._tokenizer is None:
            yield {"type": "error", "error": f"L4 GPU unavailable: {self._error_msg}"}
            return

        if not self._infer_lock.acquire(blocking=False):
            yield {"type": "error", "error": "L4 GPU is actively streaming another request."}
            return

        try:
            max_tokens = max(64, min(2048, int(query_params.get("max_tokens", "256"))))
            include_controls = query_params.get("include_controls", "1") != "0"
            run_key, dec_key, short_title, short_sub, pert = engine.resolve_live_request(query_params)
            comp = engine.compartment_for_run(run_key)
            dec = engine.decoders[dec_key]
            cell_id, genes, ctrl_expr, is_measured = engine.load_cell_profile(dec_key, run_key=run_key)
            gene_to_idx = {g: i for i, g in enumerate(genes)}
            baseline = compute_mean_shift_baseline(genes, ctrl_expr, dec.mean_deltas_upper)

            cand_bundle = build_prompt_bundle(
                decoder_key=dec_key,
                cell_identifier=cell_id,
                perturbation=pert,
                genes=genes,
                control_expr=ctrl_expr,
                mean_deltas_upper=dec.mean_deltas_upper,
                kg_index=engine.kg_index,
                gene_vocab=engine.gene_vocab,
            )
            cand_prompt_toks = int(
                self._tokenizer(
                    cand_bundle.wrapped_wire_prompt,
                    return_tensors="pt",
                    add_special_tokens=False,
                )["input_ids"].shape[1]
            )

            gpu_bundle = engine._load_gpu_bundle()
            runs_dict: dict[str, Any] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
            tau_cell = 0.10
            tau_hum = 0.10
            tau_apc = 0.10
            if dec_key == "parse" and "adjuvant_provocation_reference" in runs_dict:
                ref_res = engine._parse_clean_residual(
                    str(runs_dict["adjuvant_provocation_reference"]["raw_residual_text"]),
                    set(genes),
                )
                ref_dec = dec.reconstruct(ref_res, genes, ctrl_expr, max_trace_samples=0)
                ref_ev = evaluate_separation(ref_dec, engine.prereg)
                tau_cell = max(engine.prereg.tau_min_lfc, engine.prereg.tau_fraction * max(0.20, ref_ev.ifn_score))
                tau_hum = max(engine.prereg.tau_min_lfc, engine.prereg.tau_fraction * max(0.20, ref_ev.humoral_score))
                tau_apc = max(engine.prereg.tau_min_lfc, engine.prereg.tau_fraction * max(0.20, ref_ev.apc_score))

            init_sep = _fast_panel_separation(
                dec=dec,
                prereg=engine.prereg,
                gene_to_idx=gene_to_idx,
                baseline=baseline,
                ctrl_expr=ctrl_expr,
                up_ranks={},
                down_ranks={},
                n_up=0.0,
                n_down=0.0,
                tau_cellular=tau_cell,
                tau_humoral=tau_hum,
                tau_apc=tau_apc,
            )
            init_bio = fast_bio_programs_incremental(
                dec=dec,
                gene_to_idx=gene_to_idx,
                baseline=baseline,
                ctrl_expr=ctrl_expr,
                up_ranks={},
                down_ranks={},
                n_up=0.0,
                n_down=0.0,
                compartment=comp,
            )

            init_storm = fast_storm_uncoupling_incremental(
                dec=dec,
                gene_to_idx=gene_to_idx,
                baseline=baseline,
                ctrl_expr=ctrl_expr,
                up_ranks={},
                down_ranks={},
                n_up=0.0,
                n_down=0.0,
                compartment=comp,
            )

            (_, neg_title, neg_pert), (_, pos_title, pos_pert) = engine.matched_control_specs(
                dec_key, run_key=run_key
            )

            initial_trace = {
                "run_key": run_key,
                "compartment": comp,
                "title": short_title,
                "subtitle": short_sub,
                "label": short_title,
                "is_measured_control_cell": is_measured,
                "cell_identifier": cell_id,
                "decoder_key": dec_key,
                "decoder_gene_count": len(genes),
                "storm_discovery": init_storm,
                "control_trio": {
                    "negative_control": {
                        "role": "negative_control",
                        "title": neg_title,
                        "up_count": 0,
                        "down_count": 0,
                        "generated_token_count": 0,
                        "bio_programs": init_bio,
                        "storm_uncoupling": init_storm,
                        "separation": init_sep,
                    },
                    "positive_control": {
                        "role": "positive_control",
                        "title": pos_title,
                        "up_count": 0,
                        "down_count": 0,
                        "generated_token_count": 0,
                        "bio_programs": init_bio,
                        "storm_uncoupling": init_storm,
                        "separation": init_sep,
                    },
                },
                "gpu_run_telemetry": {
                    "device_name": self._device_name,
                    "peak_vram_mib": self._weights_vram_mib,
                    "weights_vram_mib": self._weights_vram_mib,
                    "prompt_token_count": cand_prompt_toks,
                    "generated_token_count": 0,
                    "latency_seconds": 0.0,
                },
                "parse_control_cell_meta": gpu_bundle.get("parse_control_cell_meta", {}),
                "prompt": {
                    "sha256_digest": cand_bundle.sha256_digest,
                    "perturbation_kind": cand_bundle.perturbation_kind,
                    "perturbation_block": cand_bundle.perturbation_block,
                    "source_top15": list(cand_bundle.source_sentence.ranked_genes[:15]),
                    "mean_global_top15": list(cand_bundle.mean_global_sentence.ranked_genes[:15]),
                    "total_positive_genes": cand_bundle.source_sentence.total_positive_genes,
                    "wire_preview_head": cand_bundle.wrapped_wire_prompt[:900],
                    "wire_preview_tail": cand_bundle.wrapped_wire_prompt[-360:],
                },
                "residual": {
                    "raw_preview": "",
                    "up_count": 0,
                    "down_count": 0,
                    "up_top20": [],
                    "down_top20": [],
                    "is_synthetic_fixture": False,
                },
                "decoder_traces": [],
                "bio_programs": init_bio,
                "global_extremes": {"rms_residual_shift": 0.0, "top_up": [], "top_down": []},
                "separation": init_sep,
            }
            yield {
                "type": "prompt_ready",
                "prompt_token_count": cand_prompt_toks,
                "initial_trace": initial_trace,
            }

            arm_plan: list[tuple[str, str, str, str, str, Any]] = []
            if include_controls:
                arm_plan.append(
                    (
                        "negative_control",
                        "Neg Ctrl",
                        "Negative Control",
                        f"live_neg__{run_key}",
                        neg_title,
                        neg_pert,
                    )
                )
                arm_plan.append(
                    (
                        "positive_control",
                        "Pos Ctrl",
                        "Positive Control",
                        f"live_pos__{run_key}",
                        pos_title,
                        pos_pert,
                    )
                )
            arm_plan.append(
                (
                    "candidate",
                    "Candidate",
                    "Candidate",
                    run_key,
                    short_title,
                    pert,
                )
            )

            trio_t0 = time.time()
            total_gen_tokens = 0
            arm_total = len(arm_plan)

            for arm_idx, (arm_role, arm_short, arm_label, arm_rk, arm_title, arm_pert) in enumerate(arm_plan, start=1):
                if stop_event.is_set():
                    break
                arm_bundle = (
                    cand_bundle
                    if arm_role == "candidate"
                    else build_prompt_bundle(
                        decoder_key=dec_key,
                        cell_identifier=cell_id,
                        perturbation=arm_pert,
                        genes=genes,
                        control_expr=ctrl_expr,
                        mean_deltas_upper=dec.mean_deltas_upper,
                        kg_index=engine.kg_index,
                        gene_vocab=engine.gene_vocab,
                    )
                )
                enc = self._tokenizer(
                    arm_bundle.wrapped_wire_prompt,
                    return_tensors="pt",
                    add_special_tokens=False,
                ).to("cuda:0")
                prompt_tok_len = int(enc["input_ids"].shape[1])

                yield {
                    "type": "arm_start",
                    "arm_role": arm_role,
                    "arm_short": arm_short,
                    "arm_label": arm_label,
                    "arm_title": arm_title,
                    "arm_index": arm_idx,
                    "arm_total": arm_total,
                    "prompt_token_count": prompt_tok_len,
                }

                tok_q: queue.Queue[int | None] = queue.Queue()
                streamer = TokenIdQueueStreamer(tok_q)
                stop_crit = StoppingCriteriaList([EventStoppingCriteria(stop_event)])
                gen_err: list[Exception] = []

                def _run_generate(enc_tensors: Any = enc, st_obj: Any = streamer, sc_obj: Any = stop_crit) -> None:
                    try:
                        torch.manual_seed(20261214)
                        torch.cuda.manual_seed_all(20261214)
                        torch.cuda.reset_peak_memory_stats(0)
                        with torch.no_grad():
                            self._lm.generate(
                                **enc_tensors,
                                max_new_tokens=max_tokens,
                                do_sample=True,
                                temperature=0.7,
                                pad_token_id=self._tokenizer.pad_token_id,
                                eos_token_id=self._eos_ids,
                                streamer=st_obj,
                                stopping_criteria=sc_obj,
                            )
                    except Exception as exc:
                        gen_err.append(exc)
                        tok_q.put(None)

                gen_thread = threading.Thread(target=_run_generate, name=f"l4-gen-{arm_role}", daemon=True)
                t0 = time.time()
                gen_thread.start()

                gen_ids: list[int] = []
                processed_parts = 0
                seen_syms: set[str] = set()
                up_ranks: dict[str, int] = {}
                down_ranks: dict[str, int] = {}
                raw_so_far = ""

                def _consume_arm_tokens(parts_slice: list[str], elapsed: float, tps: float, vram: float) -> Iterator[dict[str, object]]:
                    for raw_tok in parts_slice:
                        if len(raw_tok) < 2 or raw_tok[0] not in ("+", "-"):
                            continue
                        sym = raw_tok[1:].upper()
                        if sym not in gene_to_idx or sym in seen_syms:
                            continue
                        seen_syms.add(sym)
                        is_up = 1.0 if raw_tok[0] == "+" else 0.0
                        if is_up > 0.5:
                            rk_idx = len(up_ranks)
                            up_ranks[sym] = rk_idx
                        else:
                            rk_idx = len(down_ranks)
                            down_ranks[sym] = rk_idx
                        g_idx = gene_to_idx[sym]
                        trace_sample = dec.trace_single_gene(
                            gene_symbol=sym,
                            is_up=is_up,
                            rank_zero_based=rk_idx,
                            n_up=float(len(up_ranks)),
                            n_down=float(len(down_ranks)),
                            baseline_expr=baseline[g_idx],
                            control_expr=ctrl_expr[g_idx],
                        )
                        live_sep = _fast_panel_separation(
                            dec=dec,
                            prereg=engine.prereg,
                            gene_to_idx=gene_to_idx,
                            baseline=baseline,
                            ctrl_expr=ctrl_expr,
                            up_ranks=up_ranks,
                            down_ranks=down_ranks,
                            n_up=float(len(up_ranks)),
                            n_down=float(len(down_ranks)),
                            tau_cellular=tau_cell,
                            tau_humoral=tau_hum,
                            tau_apc=tau_apc,
                        )
                        live_bio = fast_bio_programs_incremental(
                            dec=dec,
                            gene_to_idx=gene_to_idx,
                            baseline=baseline,
                            ctrl_expr=ctrl_expr,
                            up_ranks=up_ranks,
                            down_ranks=down_ranks,
                            n_up=float(len(up_ranks)),
                            n_down=float(len(down_ranks)),
                            compartment=comp,
                        )
                        live_storm = fast_storm_uncoupling_incremental(
                            dec=dec,
                            gene_to_idx=gene_to_idx,
                            baseline=baseline,
                            ctrl_expr=ctrl_expr,
                            up_ranks=up_ranks,
                            down_ranks=down_ranks,
                            n_up=float(len(up_ranks)),
                            n_down=float(len(down_ranks)),
                            compartment=comp,
                        )
                        yield {
                            "type": "gene_token",
                            "arm_role": arm_role,
                            "arm_short": arm_short,
                            "arm_title": arm_title,
                            "arm_index": arm_idx,
                            "arm_total": arm_total,
                            "token": f"{'+' if is_up > 0.5 else '-'}{sym}",
                            "up_count": len(up_ranks),
                            "down_count": len(down_ranks),
                            "generated_tokens": len(gen_ids),
                            "elapsed_s": elapsed,
                            "tok_per_sec": tps,
                            "vram_mib": vram,
                            "raw_preview": raw_so_far[:600],
                            "decoder_trace": asdict(trace_sample),
                            "bio_programs": live_bio,
                            "storm_uncoupling": live_storm,
                            "separation": live_sep,
                        }

                while True:
                    if stop_event.is_set():
                        break
                    try:
                        tid = tok_q.get(timeout=180.0)
                    except queue.Empty:
                        stop_event.set()
                        break
                    if tid is None:
                        break

                    gen_ids.append(tid)
                    raw_so_far = self._tokenizer.decode(gen_ids, skip_special_tokens=True)
                    elapsed = round(max(0.01, time.time() - t0), 2)
                    tps = round(len(gen_ids) / elapsed, 1)
                    vram = round(torch.cuda.max_memory_allocated(0) / (1024 ** 2), 1)

                    all_parts = raw_so_far.split()
                    complete_parts = all_parts if (raw_so_far and raw_so_far[-1].isspace()) else all_parts[:-1]

                    emitted_gene = False
                    if len(complete_parts) > processed_parts:
                        new_slice = complete_parts[processed_parts:]
                        processed_parts = len(complete_parts)
                        for evt in _consume_arm_tokens(new_slice, elapsed, tps, vram):
                            emitted_gene = True
                            yield evt

                    if not emitted_gene and len(gen_ids) % 5 == 0:
                        yield {
                            "type": "token_tick",
                            "arm_role": arm_role,
                            "arm_short": arm_short,
                            "arm_index": arm_idx,
                            "arm_total": arm_total,
                            "generated_tokens": len(gen_ids),
                            "elapsed_s": elapsed,
                            "tok_per_sec": tps,
                            "vram_mib": vram,
                        }

                gen_thread.join(timeout=5.0)
                if gen_err:
                    yield {"type": "error", "error": str(gen_err[0])}
                    return

                elapsed = round(max(0.01, time.time() - t0), 2)
                tps = round(len(gen_ids) / elapsed, 1)
                vram = round(torch.cuda.max_memory_allocated(0) / (1024 ** 2), 1)
                final_parts = raw_so_far.split()
                if len(final_parts) > processed_parts:
                    for evt in _consume_arm_tokens(final_parts[processed_parts:], elapsed, tps, vram):
                        yield evt

                total_gen_tokens += len(gen_ids)
                clean_text = raw_so_far.strip()
                res_pred = engine._parse_clean_residual(clean_text, set(genes))
                run_record: dict[str, object] = {
                    "run_key": arm_rk,
                    "compartment": comp,
                    "label": arm_title,
                    "decoder_key": dec_key,
                    "cell_identifier": cell_id,
                    "prompt_sha256": arm_bundle.sha256_digest,
                    "prompt_token_count": prompt_tok_len,
                    "generated_token_count": len(gen_ids),
                    "latency_seconds": elapsed,
                    "peak_vram_mib": vram,
                    "raw_residual_text": clean_text,
                    "up_genes": list(res_pred.up_genes),
                    "down_genes": list(res_pred.down_genes),
                    "is_live_streamed": True,
                }
                sub_str = short_sub if arm_role == "candidate" else f"Live L4 {arm_label}"
                engine.register_ephemeral_run(arm_rk, arm_title, sub_str, arm_pert, run_record)

            total_elapsed = round(max(0.01, time.time() - trio_t0), 2)
            overall_tps = round(total_gen_tokens / total_elapsed, 1)
            final_trace = engine.run_trace({"run_key": run_key})
            yield {
                "type": "done",
                "generated_tokens": total_gen_tokens,
                "elapsed_s": total_elapsed,
                "tok_per_sec": overall_tps,
                "final_trace": final_trace,
            }
        finally:
            self._infer_lock.release()


def stage_local_runtime_files(gcs_model_dir: pathlib.Path) -> pathlib.Path:
    """Stage compact (<90 MB) decoders, vocab, and saved runs onto /tmp for <10ms local disk reads."""
    stage_root = pathlib.Path("/tmp/cork_live_stage")
    (stage_root / "configs").mkdir(parents=True, exist_ok=True)
    for cfg_name in ("preregistration.yaml", "cytokine_symbol_map.yaml"):
        src_cfg = BUNDLE_ROOT / "configs" / cfg_name
        if not src_cfg.is_file():
            src_cfg = pathlib.Path("/app/configs") / cfg_name
        shutil.copyfile(src_cfg, stage_root / "configs" / cfg_name)

    ref_dst = stage_root / "research/m0a/ref_6212145"
    for dec_key in ("parse", "tahoe"):
        sub = resolve_upstream_decoder_subpath(dec_key).split("/")[-1]
        ddir = ref_dst / "decoders" / sub
        ddir.mkdir(parents=True, exist_ok=True)
        for fn in ("config.json", "mean_delta_global.json", "model.safetensors"):
            shutil.copyfile(gcs_model_dir / "decoders" / sub / fn, ddir / fn)

    shutil.copyfile(gcs_model_dir / "kg_sentences.json", ref_dst / "kg_sentences.subset.json")
    shutil.copyfile(gcs_model_dir / "controls_sample.json", ref_dst / "controls_sample.subset.json")

    kg_dict = json.loads((ref_dst / "kg_sentences.subset.json").read_text(encoding="utf-8"))
    vocab_dir = stage_root / "research/m0a/vocab"
    vocab_dir.mkdir(parents=True, exist_ok=True)
    (vocab_dir / "kg_sentences.keys.txt").write_text(
        "\n".join(sorted(str(k).upper() for k in kg_dict.keys())) + "\n",
        encoding="utf-8",
    )
    del kg_dict

    m0b_dst = stage_root / "research/m0b"
    m0b_dst.mkdir(parents=True, exist_ok=True)
    runs_dir = RUNS_MNT / "real_m0b_m2_6212145"
    shutil.copyfile(runs_dir / "real_parse_pbmc_controls.json", m0b_dst / "real_parse_pbmc_controls.json")
    if (runs_dir / "real_parse_cd4_treg_controls.json").is_file():
        shutil.copyfile(
            runs_dir / "real_parse_cd4_treg_controls.json",
            m0b_dst / "real_parse_cd4_treg_controls.json",
        )
    shutil.copyfile(runs_dir / "real_gpu_results.json", m0b_dst / "real_gpu_results.json")
    for nov_src in (
        BUNDLE_ROOT / "research/m0b/decision2_novelty_triage.json",
        runs_dir / "decision2_novelty_triage.json",
    ):
        if nov_src.is_file():
            shutil.copyfile(nov_src, m0b_dst / "decision2_novelty_triage.json")
            break
    return stage_root


def main() -> None:
    port = int(os.environ.get("PORT", "8080"))
    gcs_model_dir = WEIGHTS_MNT / "cellgemma_e4b_6212145"
    t0 = time.time()
    stage_root = stage_local_runtime_files(gcs_model_dir)
    print(f"[LiveL4] Staged metadata & decoders to {stage_root} in {time.time() - t0:.2f}s", flush=True)

    streamer = LiveCellGemmaGpuStreamer(gcs_model_dir)
    engine = TelemetryEngine(stage_root, live_streamer=streamer)
    srv = create_server("0.0.0.0", port, engine=engine)
    streamer.start_background_warmup()

    print(f"[LiveL4] HTTP server listening on 0.0.0.0:{port} (L4 warmup running in background)", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
