"""Gate 0: reproduce the model card's own worked examples. Nothing proceeds until this passes.

Four of the retractions in the independent re-measurement of CellGemma traced to one cause:
prompts not wrapped as the model card requires. The model will generate plausible output from
a malformed prompt rather than failing, so a passing pipeline proves nothing on its own.

The card documents two worked examples:
  1. Panobinostat, 0.5 uM, on the `tahoe` decoder, control cell 0.
  2. MYC knockdown (with its knowledge-graph sentence) on `k562`, control cell 0.

The card does not print the finished prompts, so "matches the card" is checked this way: each
prompt is built twice — once with this project's code, once with `CardReference` below, a
verbatim copy of the card's functions — and the two must be byte-identical. The card's code is
the specification; ours must not drift from it.

Stages (each runs only if the earlier ones pass):
  prompt     CPU, ~100 MB of JSON from the Hub. Builds and compares the two prompts.
  tokenizer  CPU, +40 MB. Checks the wrapped prompt fits the 16K context and gene symbols are
             single tokens (the card says the vocabulary was extended so they are).
  decoder    CPU, needs torch. Loads both decoders; checks that an empty Stage 1 output
             reconstructs to the mean-shift baseline exactly (the prior-only arms rely on it).
  generate   GPU, needs the 8B model. Samples N outputs per example and checks they parse.

Usage:
    python scripts/00_verify_reproduction.py                 # prompt + tokenizer + decoder
    python scripts/00_verify_reproduction.py --stages prompt
    python scripts/00_verify_reproduction.py --stages generate   # on a GPU box
Writes results/gate0/<stage>.json with hashes, so the pass is evidence, not a claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config, prompts  # noqa: E402

OUT = ROOT / "results" / "gate0"

EXAMPLES = [
    {
        "name": "panobinostat_tahoe",
        "decoder": "tahoe",
        "cell_idx": 0,
        "perturbation": (
            "Drug name: Panobinostat\n"
            "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
            "Concentration: 0.5 uM"
        ),
    },
    {
        "name": "myc_knockdown_k562",
        "decoder": "k562",
        "cell_idx": 0,
        "perturbation": None,  # "Gene knockdown: " + kg["MYC"].strip(), filled at runtime
    },
]


class CardReference:
    """Verbatim copies of the model card's functions. Do not edit to match our code — it is the spec."""

    PREAMBLE = (
        "Examine how the single-cell sample, captured in 'Source:', responds "
        "transcriptionally to the perturbation under the stated experimental "
        "conditions. You are given the dataset-wide average prediction in 'Mean "
        "Global prediction:' and you need to predict the residual from that mean "
        "to the true final expression."
    )

    @staticmethod
    def load_control_cell(controls_all, dataset: str, cell_idx: int, mean_deltas: dict):
        controls = controls_all[dataset]
        genes = [g.upper() for g in controls["genes"]]
        cell = controls["cells"][cell_idx]
        ctrl_expr = np.array(cell["expression"], dtype=np.float32)
        mean_deltas = {k.upper(): float(v) for k, v in mean_deltas.items()}
        mean_vec = np.array([mean_deltas[g] for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)
        return genes, ctrl_expr, baseline

    @staticmethod
    def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
        ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
        return " ".join(ranked[:k])

    @classmethod
    def build_prompt(cls, perturbation_text, genes, ctrl_expr, baseline) -> str:
        return (
            f"{cls.PREAMBLE}\n\n{perturbation_text}\n\n"
            f"Source: {cls.top_genes(ctrl_expr, genes)}\n\n"
            f"Mean Global prediction: {cls.top_genes(baseline, genes)}\n"
            "Target: "
        )

    @staticmethod
    def wrap(prompt: str) -> str:
        return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def sha256(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def write_record(stage: str, record: dict) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    record = {
        "stage": stage,
        "model_id": config.MODEL_ID,
        "model_revision": config.MODEL_REVISION,
        "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "python": platform.python_version(),
        "numpy": np.__version__,
        **record,
    }
    path = OUT / f"{stage}.json"
    path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return path


def load_inputs():
    """Download (or reuse from the HF cache) the JSON the card's examples need."""
    from cellgemma_audit.decoder_io import load_hf_json  # torch-free

    controls_all = load_hf_json("controls_sample.json")
    kg = load_hf_json("kg_sentences.json")
    deltas = {ex["decoder"]: load_hf_json(f"decoders/{ex['decoder']}/mean_delta_global.json") for ex in EXAMPLES}
    return controls_all, kg, deltas


def stage_prompt(failures: list[str]) -> dict:
    controls_all, kg, deltas = load_inputs()
    print(f"  controls_sample.json datasets: {sorted(controls_all)}")
    out = {"controls_sample_datasets": sorted(controls_all), "examples": []}

    for ex in EXAMPLES:
        name, dec = ex["name"], ex["decoder"]
        pert = ex["perturbation"] or f"Gene knockdown: {kg['MYC'].strip()}"

        # Reference, exactly as the card does it.
        genes, ctrl, base = CardReference.load_control_cell(controls_all, dec, ex["cell_idx"], deltas[dec])
        ref = CardReference.build_prompt(pert, genes, ctrl, base)

        # Ours.
        cell = controls_all[dec]["cells"][ex["cell_idx"]]
        our_genes = [g.upper() for g in controls_all[dec]["genes"]]
        our_ctrl = np.array(cell["expression"], dtype=np.float32)
        our_base = prompts.mean_shift_baseline(our_ctrl, our_genes, deltas[dec])
        ours = prompts.build_prompt(
            perturbation=pert,
            source_genes=prompts.top_genes(our_ctrl, our_genes),
            mean_global_genes=prompts.top_genes(our_base, our_genes),
        )

        identical = ours.text == ref
        wrapped_identical = prompts.wrap_turn(ours) == CardReference.wrap(ref)
        try:
            prompts.validate_prompt(ours)
            valid = True
        except ValueError as e:
            valid = False
            failures.append(f"{name}: our prompt fails validate_prompt: {e}")
        if not identical:
            i = next((k for k, (a, b) in enumerate(zip(ours.text, ref)) if a != b), min(len(ours.text), len(ref)))
            failures.append(
                f"{name}: prompt differs from card reference at char {i}: "
                f"ours={ours.text[max(0, i-40):i+40]!r} ref={ref[max(0, i-40):i+40]!r}"
            )
        if not wrapped_identical:
            failures.append(f"{name}: turn-wrapped prompt differs from card reference")

        # Ancillary: does the prior change the ranking at all? If Source and Mean Global are
        # identical lists, the prompt carries no prior information and the A/A0 contrast is moot.
        overlap = len(set(ours.text.split("Source: ")[1].split("\n")[0].split())
                      & set(ours.text.split("Mean Global prediction: ")[1].split("\n")[0].split()))
        rec = {
            "name": name,
            "decoder": dec,
            "cell_idx": ex["cell_idx"],
            "n_genes_in_controls": len(our_genes),
            "n_source_genes": ours.n_source_genes,
            "n_mean_global_genes": ours.n_mean_global_genes,
            "source_meanglobal_overlap": overlap,
            "prompt_chars": len(ours.text),
            "prompt_sha256": sha256(ours.text),
            "wrapped_sha256": sha256(prompts.wrap_turn(ours)),
            "byte_identical_to_card_reference": identical,
            "validates": valid,
        }
        out["examples"].append(rec)
        print(f"  {name}: identical={identical} valid={valid} source={ours.n_source_genes} "
              f"mean_global={ours.n_mean_global_genes} overlap={overlap} sha={rec['prompt_sha256'][:12]}")
        (OUT / f"{name}.prompt.txt").parent.mkdir(parents=True, exist_ok=True)
        (OUT / f"{name}.prompt.txt").write_text(ours.text, encoding="utf-8")

    unlisted = sorted(set(controls_all) - set(config.DECODERS_WITH_CONTROL_CELLS))
    if unlisted or set(config.DECODERS_WITH_CONTROL_CELLS) - set(controls_all):
        print(f"  NOTE: config.DECODERS_WITH_CONTROL_CELLS is {config.DECODERS_WITH_CONTROL_CELLS}, "
              f"controls_sample.json has {sorted(controls_all)}. Update config.")
    return out


def stage_tokenizer(failures: list[str]) -> dict:
    from huggingface_hub import hf_hub_download
    from tokenizers import Tokenizer

    tok = Tokenizer.from_file(hf_hub_download(config.MODEL_ID, "tokenizer.json", revision=config.MODEL_REVISION))
    out = {"examples": []}
    for ex in EXAMPLES:
        text = (OUT / f"{ex['name']}.prompt.txt").read_text(encoding="utf-8")
        wrapped = prompts.wrap_turn(text)
        ids = tok.encode(wrapped, add_special_tokens=False).ids
        source = text.split("Source: ")[1].split("\n")[0].split()
        multi = [g for g in source if len(tok.encode(g, add_special_tokens=False).ids) != 1]
        bos_ok = tok.token_to_id("<bos>") == ids[0]
        rec = {
            "name": ex["name"],
            "n_tokens": len(ids),
            "context_limit": 16384,
            "headroom_for_generation": 16384 - len(ids),
            "first_token_is_bos": bos_ok,
            "source_genes_not_single_token": len(multi),
            "examples_not_single_token": multi[:10],
        }
        out["examples"].append(rec)
        print(f"  {ex['name']}: {len(ids)} tokens, bos={bos_ok}, multi-token source genes={len(multi)}")
        if not bos_ok:
            failures.append(f"{ex['name']}: first token is not <bos>")
        if len(ids) >= 16384:
            failures.append(f"{ex['name']}: prompt is {len(ids)} tokens, over the 16K context")
        # Not a failure: the card says out-of-vocabulary genes fall back to subwords. Recorded.
    return out


def stage_decoder(failures: list[str]) -> dict:
    from cellgemma_audit import decoder as dec_mod

    controls_all, kg, _ = load_inputs()
    out = {"decoders": []}
    for ex in EXAMPLES:
        bundle = dec_mod.load_decoder(ex["decoder"])
        genes = [g.upper() for g in controls_all[ex["decoder"]]["genes"]]
        ctrl = np.array(controls_all[ex["decoder"]]["cells"][ex["cell_idx"]]["expression"], dtype=np.float32)
        base = prompts.mean_shift_baseline(ctrl, genes, bundle.mean_deltas)

        # Prior-only arms: empty Stage 1 output must give back the baseline exactly.
        pred, lfc = dec_mod.reconstruct("", genes, ctrl, base, bundle.model)
        prior_only_exact = bool(np.array_equal(pred, base))

        # Synthetic Stage 1 output: the top-5 Mean Global genes up, next 5 down. Checks the
        # decoder runs, is finite, keeps expression non-negative and touches only listed genes.
        mg = prompts.top_genes(base, genes)[:10]
        text = " ".join([f"+{g}" for g in mg[:5]] + [f"-{g}" for g in mg[5:]])
        pred2, _ = dec_mod.reconstruct(text, genes, ctrl, base, bundle.model)
        touched = int(np.sum(pred2 != base))
        rec = {
            "decoder": ex["decoder"],
            "input_dim": bundle.input_dim,
            "hidden_dims": bundle.hidden_dims,
            "n_mean_deltas": len(bundle.mean_deltas),
            "prior_only_reconstructs_baseline_exactly": prior_only_exact,
            "synthetic_finite": bool(np.isfinite(pred2).all()),
            "synthetic_min_expr": float(pred2.min()),
            "synthetic_genes_touched": touched,
        }
        out["decoders"].append(rec)
        print(f"  {ex['decoder']}: input_dim={bundle.input_dim} hidden={bundle.hidden_dims} "
              f"prior_only_exact={prior_only_exact} touched={touched} min={pred2.min():.4g}")
        if bundle.input_dim != 4 + dec_mod.N_TASKS:
            failures.append(f"{ex['decoder']}: input_dim {bundle.input_dim} != 12 documented on the card")
        if not prior_only_exact:
            failures.append(f"{ex['decoder']}: empty output does not reconstruct the baseline")
        if not np.isfinite(pred2).all() or pred2.min() < -1e-5:
            failures.append(f"{ex['decoder']}: synthetic reconstruction not finite / negative")
        if touched > 10:
            failures.append(f"{ex['decoder']}: decoder changed {touched} genes for 10 listed")
    return out


def stage_generate(failures: list[str]) -> dict:
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    if not torch.cuda.is_available():
        failures.append("generate stage needs a CUDA GPU")
        return {}
    tok = AutoTokenizer.from_pretrained(config.MODEL_ID, revision=config.MODEL_REVISION)
    model = AutoModelForCausalLM.from_pretrained(
        config.MODEL_ID, revision=config.MODEL_REVISION, device_map="auto", dtype=torch.bfloat16
    ).eval()
    eot = tok.convert_tokens_to_ids("<turn|>")
    out = {"examples": [], "device": torch.cuda.get_device_name(0)}
    for ex in EXAMPLES:
        text = (OUT / f"{ex['name']}.prompt.txt").read_text(encoding="utf-8")
        inputs = tok(prompts.wrap_turn(text), return_tensors="pt", add_special_tokens=False).to(model.device)
        samples = []
        for s in range(config.N_SAMPLES_PER_PROMPT):
            torch.manual_seed(config.SEED + s)
            with torch.no_grad():
                o = model.generate(**inputs, max_new_tokens=config.MAX_NEW_TOKENS, do_sample=True,
                                   temperature=config.TEMPERATURE, pad_token_id=tok.pad_token_id,
                                   eos_token_id=[tok.eos_token_id, eot])
            gen = tok.decode(o[0, inputs["input_ids"].shape[1]:], skip_special_tokens=True).strip()
            toks = gen.split()
            n_up = sum(t.startswith("+") for t in toks)
            n_down = sum(t.startswith("-") for t in toks)
            samples.append({"seed": config.SEED + s, "n_tokens_out": len(toks), "n_up": n_up,
                            "n_down": n_down, "unsigned_tokens": len(toks) - n_up - n_down,
                            "head": gen[:200], "sha256": sha256(gen)})
            print(f"  {ex['name']} sample {s}: up={n_up} down={n_down} other={len(toks)-n_up-n_down}")
            if n_up + n_down == 0:
                failures.append(f"{ex['name']} sample {s}: no +GENE/-GENE tokens in output")
        out["examples"].append({"name": ex["name"], "samples": samples})
    return out


STAGES = {"prompt": stage_prompt, "tokenizer": stage_tokenizer, "decoder": stage_decoder, "generate": stage_generate}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stages", default="prompt,tokenizer,decoder",
                    help="comma-separated, from: " + ",".join(STAGES))
    args = ap.parse_args()

    if "TODO" in config.MODEL_REVISION or config.MODEL_REVISION == "main":
        print("GATE 0 FAILED\n  - config.MODEL_REVISION is unset.")
        return 1

    for stage in [s.strip() for s in args.stages.split(",") if s.strip()]:
        if stage not in STAGES:
            print(f"unknown stage {stage!r}")
            return 2
        print(f"[{stage}]")
        failures: list[str] = []
        record = STAGES[stage](failures)
        record["passed"] = not failures
        record["failures"] = failures
        path = write_record(stage, record)
        if failures:
            print(f"\nGATE 0 FAILED at stage {stage!r} (record: {path.relative_to(ROOT)})\n")
            for f in failures:
                print(f"  - {f}")
            print("\nDo not run any other script until this passes.")
            return 1
        print(f"  passed -> {path.relative_to(ROOT)}")

    print("\nGate 0 stages passed. Record the revision, date and stages in LOG.md.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
