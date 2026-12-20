"""Pure-Python / IEEE-754 float32 ExpressionDecoder for CellGemma's decode pass.

Derived from the Apache-2.0 reference ExpressionDecoder and reconstruct() specification in
google/cellgemma-e4b README.md (rev 6212145e0131d3744171739ea5232afc6aaa7c76).
MODIFICATION NOTICE (Apache License 2.0 §4(b)):
  Modified by Dr. Gretchen Boria (Cork M0b spike, 2026-12-13): reimplemented safetensors
  deserialization and MLP inference in zero-dependency pure Python 3.11 for disk-constrained
  CPU execution, and added per-layer hidden-unit activation tracing (DecoderTraceSample).
"""
from __future__ import annotations

import json
import math
import pathlib
import struct
from typing import Mapping, Sequence

from cork.contracts import DecodedExpression, DecoderTraceSample, ResidualPrediction
from cork.data.cell_sentence import compute_mean_shift_baseline
from cork.decode.registry import resolve_local_decoder_dir

MEAN_GLOBAL_TASK_ONE_HOT: tuple[float, ...] = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0)


def load_safetensors_f32(path: pathlib.Path) -> dict[str, tuple[tuple[int, ...], tuple[float, ...]]]:
    """Read float32 tensors from a safetensors file without external dependencies."""
    raw = pathlib.Path(path).read_bytes()
    if len(raw) < 8:
        raise ValueError(f"Truncated safetensors file: {path}")
    header_len = struct.unpack("<Q", raw[:8])[0]
    header_end = 8 + header_len
    header = json.loads(raw[8:header_end].decode("utf-8"))
    payload = memoryview(raw)[header_end:]

    tensors: dict[str, tuple[tuple[int, ...], tuple[float, ...]]] = {}
    for name, meta in header.items():
        if name == "__metadata__":
            continue
        dtype = meta["dtype"]
        if dtype != "F32":
            continue
        shape = tuple(int(dim) for dim in meta["shape"])
        start, end = int(meta["data_offsets"][0]), int(meta["data_offsets"][1])
        n_floats = (end - start) // 4
        floats = struct.unpack(f"<{n_floats}f", payload[start:end])
        tensors[name] = (shape, floats)
    return tensors


class PureExpressionDecoder:
    """Exact replica of CellGemma's dataset-specific ExpressionDecoder MLP in eval() mode."""

    def __init__(
        self,
        *,
        decoder_key: str,
        input_dim: int,
        hidden_dims: Sequence[int],
        tensors: Mapping[str, tuple[tuple[int, ...], tuple[float, ...]]],
        mean_deltas_upper: Mapping[str, float],
        max_exp_arg: float = 88.0,
    ) -> None:
        self.decoder_key = decoder_key
        self.input_dim = int(input_dim)
        self.hidden_dims = tuple(int(h) for h in hidden_dims)
        self.max_exp_arg = float(max_exp_arg)
        self.mean_deltas_upper = dict(mean_deltas_upper)

        d_in = self.input_dim + 1
        self._bn_weight = tensors["bn0.weight"][1]
        self._bn_bias = tensors["bn0.bias"][1]
        self._bn_mean = tensors["bn0.running_mean"][1]
        self._bn_var = tensors["bn0.running_var"][1]
        if len(self._bn_weight) != d_in:
            raise ValueError(f"BatchNorm dimension mismatch: expected {d_in}, got {len(self._bn_weight)}")
        self._bn_inv_std = tuple(1.0 / math.sqrt(v + 1e-5) for v in self._bn_var)

        # Sequential indices in upstream ExpressionDecoder:
        # mlp.0 = bn0, mlp.1 = Linear0, mlp.2 = ReLU, mlp.3 = Linear1, mlp.4 = ReLU,
        # mlp.5 = Linear2, mlp.6 = ReLU, mlp.7 = Final Linear(32 -> 1)
        self._linear_layers: list[tuple[int, int, tuple[float, ...], tuple[float, ...]]] = []
        seq_idx = 1
        prev_d = d_in
        for h in self.hidden_dims:
            w_shape, w_vals = tensors[f"mlp.{seq_idx}.weight"]
            _, b_vals = tensors[f"mlp.{seq_idx}.bias"]
            if w_shape != (h, prev_d):
                raise ValueError(f"Layer mlp.{seq_idx} shape {w_shape} != {(h, prev_d)}")
            self._linear_layers.append((h, prev_d, w_vals, b_vals))
            prev_d = h
            seq_idx += 2
        out_shape, out_w = tensors[f"mlp.{seq_idx}.weight"]
        _, out_b = tensors[f"mlp.{seq_idx}.bias"]
        if out_shape != (1, prev_d):
            raise ValueError(f"Output layer shape {out_shape} != {(1, prev_d)}")
        self._out_w = out_w
        self._out_b = out_b[0]

    @classmethod
    def from_local_bundle(cls, base_ref_dir: pathlib.Path, decoder_key: str) -> PureExpressionDecoder:
        ddir = resolve_local_decoder_dir(base_ref_dir, decoder_key)
        cfg = json.loads((ddir / "config.json").read_text(encoding="utf-8"))
        tensors = load_safetensors_f32(ddir / "model.safetensors")
        raw_deltas = json.loads((ddir / "mean_delta_global.json").read_text(encoding="utf-8"))
        mean_deltas_upper = {str(k).upper(): float(v) for k, v in raw_deltas.items()}
        return cls(
            decoder_key=decoder_key,
            input_dim=int(cfg["input_dim"]),
            hidden_dims=cfg["hidden_dims"],
            tensors=tensors,
            mean_deltas_upper=mean_deltas_upper,
        )

    def forward_single(
        self,
        features_12: Sequence[float],
        baseline_scalar: float,
    ) -> tuple[float, float, tuple[float, ...], tuple[int, ...]]:
        """Evaluate one gene through BatchNorm1d -> 3x(Linear+ReLU) -> Linear -> soft-clamp.

        Returns (bounded_delta, raw_pre_clamp, bn0_out, active_relu_counts_per_layer).
        Matches upstream ExpressionDecoder.forward verbatim:
            ctrl_safe = ctrl - where(x >= 0, eps, -eps)
            exp_term = clamp(x / ctrl_safe, max=88.0)
            neg_delta = ctrl_safe * (exp(exp_term) - 1.0)
            return where(x > 0, x, neg_delta) + eps
        """
        eps = 1e-6
        ctrl = float(baseline_scalar)
        vec = list(float(f) for f in features_12) + [ctrl]
        bn_out = [
            (vec[j] - self._bn_mean[j]) * self._bn_inv_std[j] * self._bn_weight[j] + self._bn_bias[j]
            for j in range(len(vec))
        ]
        act = bn_out
        active_counts: list[int] = []
        for out_dim, in_dim, weights, bias in self._linear_layers:
            nxt: list[float] = []
            active_n = 0
            for row in range(out_dim):
                row_off = row * in_dim
                acc = bias[row]
                for col in range(in_dim):
                    acc += weights[row_off + col] * act[col]
                if acc > 0.0:
                    nxt.append(acc)
                    active_n += 1
                else:
                    nxt.append(0.0)
            act = nxt
            active_counts.append(active_n)

        raw_x = self._out_b + sum(self._out_w[c] * act[c] for c in range(len(act)))
        ctrl_safe = ctrl - (eps if raw_x >= 0.0 else -eps)
        if raw_x > 0.0:
            bounded = raw_x + eps
        else:
            # Guard exact zero ctrl_safe edge case mathematically (ctrl_safe == -eps or +eps is nonzero unless ctrl == eps)
            if abs(ctrl_safe) < 1e-12:
                exp_term = self.max_exp_arg if raw_x > 0 else -self.max_exp_arg
            else:
                exp_term = min(raw_x / ctrl_safe, self.max_exp_arg)
            neg_delta = ctrl_safe * (math.exp(exp_term) - 1.0)
            bounded = neg_delta + eps
        return bounded, raw_x, tuple(bn_out), tuple(active_counts)

    def forward_single_detailed(
        self,
        features_12: Sequence[float],
        baseline_scalar: float,
    ) -> dict[str, object]:
        """Run exact forward pass and capture all 13 inputs, 96 hidden ReLU units, and real weight fluxes."""
        bounded, raw_x, bn_out, active_counts = self.forward_single(features_12, baseline_scalar)
        raw_vec = tuple(float(f) for f in features_12) + (float(baseline_scalar),)

        layer_acts: list[tuple[float, ...]] = []
        layer_top_edges: list[tuple[tuple[int, int, float], ...]] = []
        prev_act = bn_out

        for layer_idx, (out_dim, in_dim, weights, bias) in enumerate(self._linear_layers):
            nxt: list[float] = []
            for row in range(out_dim):
                row_off = row * in_dim
                acc = bias[row]
                for col in range(in_dim):
                    acc += weights[row_off + col] * prev_act[col]
                nxt.append(acc if acc > 0.0 else 0.0)

            # Collect ONLY real active synapses: source must be non-zero and destination ReLU > 0
            cand_edges: list[tuple[int, int, float]] = []
            for dst in range(out_dim):
                if nxt[dst] <= 0.0:
                    continue
                row_off = dst * in_dim
                for src in range(in_dim):
                    if layer_idx > 0 and prev_act[src] <= 0.0:
                        continue
                    flux = weights[row_off + src] * prev_act[src]
                    if abs(flux) > 1e-5:
                        cand_edges.append((src, dst, round(flux, 5)))
            cand_edges.sort(key=lambda item: abs(item[2]), reverse=True)
            keep_k = 18 if layer_idx == 0 else 22
            layer_top_edges.append(tuple(cand_edges[:keep_k]))
            nxt_tuple = tuple(round(v, 5) for v in nxt)
            layer_acts.append(nxt_tuple)
            prev_act = nxt

        out_edges: list[tuple[int, int, float]] = []
        for src in range(len(prev_act)):
            if prev_act[src] > 0.0:
                flux = self._out_w[src] * prev_act[src]
                out_edges.append((src, 0, round(flux, 6)))
        out_edges.sort(key=lambda item: abs(item[2]), reverse=True)

        return {
            "bounded": bounded,
            "raw_x": raw_x,
            "raw_inputs": tuple(round(v, 5) for v in raw_vec),
            "bn0_out": tuple(round(v, 5) for v in bn_out),
            "active_counts": active_counts,
            "h1": layer_acts[0],
            "h2": layer_acts[1],
            "h3": layer_acts[2],
            "edges_01": layer_top_edges[0],
            "edges_12": layer_top_edges[1],
            "edges_23": layer_top_edges[2],
            "edges_3out": tuple(out_edges),
            "out_bias": round(self._out_b, 6),
        }

    def trace_single_gene(
        self,
        *,
        gene_symbol: str,
        is_up: float,
        rank_zero_based: int,
        n_up: float,
        n_down: float,
        baseline_expr: float,
        control_expr: float,
    ) -> DecoderTraceSample:
        """Compute full 13 -> 32 -> 32 -> 32 -> 1 safetensors activation trace for one gene."""
        feats_12 = (float(is_up), float(rank_zero_based), float(n_up), float(n_down)) + MEAN_GLOBAL_TASK_ONE_HOT
        det = self.forward_single_detailed(feats_12, baseline_expr)
        delta = float(det["bounded"])
        raw_x = float(det["raw_x"])
        active_counts = det["active_counts"]
        pred_val = float(baseline_expr) + delta
        return DecoderTraceSample(
            gene_symbol=gene_symbol,
            is_up=float(is_up),
            rank_zero_based=int(rank_zero_based),
            baseline_expr=float(baseline_expr),
            control_expr=float(control_expr),
            bn0_out=det["bn0_out"],  # type: ignore[arg-type]
            hidden_l1_active=active_counts[0],  # type: ignore[index]
            hidden_l2_active=active_counts[1],  # type: ignore[index]
            hidden_l3_active=active_counts[2],  # type: ignore[index]
            raw_pre_clamp=raw_x,
            bounded_residual_delta=delta,
            predicted_expr=pred_val,
            predicted_lfc=pred_val - float(control_expr),
            raw_inputs=det["raw_inputs"],  # type: ignore[arg-type]
            hidden_l1_post_relu=det["h1"],  # type: ignore[arg-type]
            hidden_l2_post_relu=det["h2"],  # type: ignore[arg-type]
            hidden_l3_post_relu=det["h3"],  # type: ignore[arg-type]
            top_edges_bn_to_l1=det["edges_01"],  # type: ignore[arg-type]
            top_edges_l1_to_l2=det["edges_12"],  # type: ignore[arg-type]
            top_edges_l2_to_l3=det["edges_23"],  # type: ignore[arg-type]
            edges_l3_to_out=det["edges_3out"],  # type: ignore[arg-type]
            out_bias=float(det["out_bias"]),  # type: ignore[arg-type]
        )

    def reconstruct(
        self,
        residual: ResidualPrediction,
        genes: Sequence[str],
        control_expr: Sequence[float],
        *,
        mean_shift_baseline: Sequence[float] | None = None,
        max_trace_samples: int = 12,
    ) -> DecodedExpression:
        """Map ranked +GENE/-GENE residual prediction into continuous expression and LFC vectors."""
        genes_upper = tuple(g.upper() for g in genes)
        ctrl_tuple = tuple(float(v) for v in control_expr)
        baseline = (
            tuple(float(v) for v in mean_shift_baseline)
            if mean_shift_baseline is not None
            else compute_mean_shift_baseline(genes_upper, ctrl_tuple, self.mean_deltas_upper)
        )
        gene_to_idx = {g: i for i, g in enumerate(genes_upper)}
        up_valid = [g for g in residual.up_genes if g in gene_to_idx]
        down_valid = [g for g in residual.down_genes if g in gene_to_idx]

        residual_vec = [0.0] * len(genes_upper)
        n_up = float(len(up_valid))
        n_down = float(len(down_valid))

        # Interleave top +UP and -DOWN ranks for trace samples so both signs are inspectable
        trace_targets: set[tuple[float, int]] = set()
        max_r = max(len(up_valid), len(down_valid))
        for r in range(max_r):
            if len(trace_targets) >= max_trace_samples:
                break
            if r < len(up_valid):
                trace_targets.add((1.0, r))
            if len(trace_targets) >= max_trace_samples:
                break
            if r < len(down_valid):
                trace_targets.add((0.0, r))

        trace_map: dict[tuple[float, int], DecoderTraceSample] = {}
        for is_up, g_list in ((1.0, up_valid), (0.0, down_valid)):
            for rank, sym in enumerate(g_list):
                idx = gene_to_idx[sym]
                b_val = baseline[idx]
                if (is_up, rank) in trace_targets:
                    ts = self.trace_single_gene(
                        gene_symbol=sym,
                        is_up=is_up,
                        rank_zero_based=rank,
                        n_up=n_up,
                        n_down=n_down,
                        baseline_expr=b_val,
                        control_expr=ctrl_tuple[idx],
                    )
                    delta = ts.bounded_residual_delta
                    trace_map[(is_up, rank)] = ts
                else:
                    feats_12 = (is_up, float(rank), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
                    delta, _, _, _ = self.forward_single(feats_12, b_val)
                residual_vec[idx] = delta

        traces: list[DecoderTraceSample] = []
        for r in range(max_r):
            if (1.0, r) in trace_map:
                traces.append(trace_map[(1.0, r)])
            if (0.0, r) in trace_map:
                traces.append(trace_map[(0.0, r)])

        predicted_expr = tuple(baseline[i] + residual_vec[i] for i in range(len(genes_upper)))
        predicted_lfc = tuple(predicted_expr[i] - ctrl_tuple[i] for i in range(len(genes_upper)))
        return DecodedExpression(
            decoder_key=self.decoder_key,
            genes=genes_upper,
            control_expr=ctrl_tuple,
            mean_shift_baseline=baseline,
            predicted_expr=predicted_expr,
            predicted_lfc=predicted_lfc,
            trace_samples=tuple(traces),
            is_synthetic_lm_fixture=residual.is_synthetic_fixture,
        )
