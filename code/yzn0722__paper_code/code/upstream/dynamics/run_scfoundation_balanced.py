"""Fixed scFoundation pseudotime protocol. See docs/scfoundation_dynamics.md."""
import argparse
import copy
import hashlib
import json
import sys
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pandas as pd
import torch

try:
    from .pseudotime_utils import load_aligned_pseudotime, split_pseudotime_quantiles
    from .scfoundation_backend import enable_flash_encoder, init_weights_xavier_normal
except ImportError:
    from pseudotime_utils import load_aligned_pseudotime, split_pseudotime_quantiles
    from scfoundation_backend import enable_flash_encoder, init_weights_xavier_normal

STEPS, KEEP, EPS = 16, 0.9, 1e-3
MODEL_SHA = "078c5938c3bcaf5b8381b7d12fd00de888775b4fe6ce3c54d6c07e1d7132d52e"
PROTOCOL = Path(__file__).with_name("scfoundation_panels.json")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def model_hash(model):
    digest = hashlib.sha256()
    for name, tensor in model.state_dict().items():
        digest.update(name.encode())
        digest.update(tensor.detach().cpu().contiguous().numpy().tobytes())
    return digest.hexdigest()


def signs(x):
    x = np.asarray(x, dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError("Non-finite change")
    return (x > EPS).astype(int) - (x < -EPS).astype(int)


def score(truth, prediction):
    t, y = signs(truth), signs(prediction)
    if t.ndim != 1 or t.shape != y.shape or not t.size or (t == 0).any():
        raise ValueError("Expected aligned non-neutral reference labels")
    recalls = {name: float(np.mean(y[t == v] == v)) if (t == v).any() else None
               for name, v in (("up", 1), ("down", -1))}
    defined = [r for r in recalls.values() if r is not None]
    metric = "BA" if len(defined) == 2 else ("Down_recall" if t[0] < 0 else "Up_recall")
    return dict(metric=metric, score_pct=float(100 * np.mean(defined)),
                recall_up=recalls["up"], recall_down=recalls["down"],
                pred_up=int((y == 1).sum()), pred_down=int((y == -1).sum()),
                pred_flat=int((y == 0).sum()))


def prepare(full, panel, pt_path, vocab, dataset):
    """Full measured context for inference, frozen panel for retrospective evaluation."""
    for frame in (full, panel):
        if not frame.index.is_unique or not frame.columns.is_unique:
            raise ValueError("Duplicate expression identifiers")
    if not np.array_equal(full.loc[panel.index, panel.columns].values, panel.values):
        raise ValueError("Panel does not match full expression matrix")
    full, pt, stats = load_aligned_pseudotime(full.loc[:, panel.columns], pt_path)
    early, late, _, _ = split_pseudotime_quantiles(pt, .2)
    lookup = {g: i for i, g in enumerate(vocab)}
    if len(lookup) != len(vocab):
        raise ValueError("Duplicate vocabulary gene")
    names = full.index.str.upper() if dataset == "mHSC-L" else full.index
    ix = np.array([lookup.get(g, -1) for g in names])
    mapped = ix >= 0
    if len(set(ix[mapped])) != mapped.sum():
        raise ValueError("Duplicate mapped gene")
    present = np.zeros(len(vocab) + 2, bool)
    present[ix[mapped]] = True
    counts = np.exp2(full.to_numpy(float).T) - 1
    if not np.isfinite(counts).all() or counts.min() < 0:
        raise ValueError("Check published log2 expression scale")
    aligned = np.zeros((len(pt), len(vocab)), dtype=np.float64)
    aligned[:, ix[mapped]] = counts[:, mapped]
    total = aligned.sum(1)
    if (total <= 0).any() or not np.isfinite(total).all():
        raise ValueError("Invalid mapped total")
    norm = np.log1p(aligned / total[:, None] * 10000).astype(np.float32)
    depth = np.log10(total).astype(np.float32)
    inputs = np.column_stack((norm, depth, depth))

    # Freeze the original top 30% BEFORE the full-context scale conversion.
    panel = panel.loc[:, full.columns]
    ids = pd.Series(ix, index=full.index).loc[panel.index].to_numpy()
    pool = np.flatnonzero(ids >= 0)
    x = panel.to_numpy(np.float32).T
    raw_change = x[late].mean(0) - x[early].mean(0)
    rank = pool[np.argsort(-np.abs(raw_change[pool]), kind="stable")]
    k = len(pool) * 3 // 10
    if k == 0 or abs(raw_change[rank[k-1]]) == abs(raw_change[rank[k]]):
        raise ValueError("Empty or ambiguous evaluation panel")
    selected = np.isin(pool, rank[:k])
    index = ids[pool]
    genes = panel.index.to_numpy()[pool]
    early_mean = norm[early].mean(0)[index]
    truth = norm[late].mean(0)[index] - early_mean
    stats.update(available=len(full), mapped=int(mapped.sum()), n_early=int(early.sum()),
                 n_late=int(late.sum()), panel_mapped=len(pool), evaluated=k,
                 up=int((truth[selected] > EPS).sum()), down=int((truth[selected] < -EPS).sum()),
                 selection_sha256=hashlib.sha256("\n".join(sorted(genes[selected])).encode()).hexdigest())
    return inputs[early], present, index, genes, selected, early_mean, truth, stats


def forward(model, gather, values, measured, mask):
    visible = (values > 0) & measured & ~mask
    visible[:, -2:] = True
    positions = torch.arange(values.shape[1], device=values.device).expand_as(values)
    enc, padding = gather(values, visible, 103)
    ep, _ = gather(positions, visible, 103)
    ep[padding] = values.shape[1]
    dec = values.clone()
    dec[mask] = 102
    with torch.cuda.amp.autocast() if values.is_cuda else nullcontext():
        out = model(x=enc, padding_label=padding, encoder_position_gene_ids=ep,
                    encoder_labels=visible, decoder_data=dec, mask_gene_name=False,
                    mask_labels=None, decoder_position_gene_ids=positions,
                    decoder_data_padding_labels=torch.zeros_like(mask))
    if out.shape != values.shape:
        raise RuntimeError("Unexpected decoder output shape")
    return out


@torch.no_grad()
def simulate(initial, present, batch, device, predict, index):
    if present[-2:].any():
        raise ValueError("Depth slots must be excluded from the update mask")
    digest = hashlib.sha256()
    output = np.empty_like(initial)
    sums = np.zeros((STEPS, len(index)), dtype=np.float64)
    measured = torch.tensor(present, device=device, dtype=torch.bool)
    for start in range(0, len(initial), batch):
        part = initial[start:start + batch]
        values = torch.tensor(part, dtype=torch.float16, device=device)
        positive = torch.tensor(part > 0, device=device) & measured
        for step in range(1, STEPS + 1):
            # Match archived CUDA stream, including shared seed keys across batches.
            rng = torch.Generator(device=device).manual_seed(1234 + start + step)
            mask = (torch.rand(values.shape, device=device, generator=rng) < .30) & positive
            mask |= (torch.rand(values.shape, device=device, generator=rng) < .03) & measured & ~positive
            digest.update(mask.cpu().numpy().tobytes())
            pred = predict(values, measured, mask)
            values[mask] = KEEP * values[mask] + (1 - KEEP) * pred[mask].clamp_min(0)
            if not torch.isfinite(values).all():
                raise FloatingPointError("Non-finite masked reconstruction")
            sums[step - 1] += values[:, index].float().sum(0).cpu().numpy()
        output[start:start + len(part)] = values.float().cpu().numpy()
    means = sums / len(initial)
    # Preserve the endpoint reduction order used by the saved gene-level scorer.
    means[-1] = output[:, index].mean(0)
    return output, means, digest.hexdigest()


def save_run(folder, data, batch, device, predict):
    initial, present, idx, genes, selected, early, truth, _ = data
    output, means, mask_hash = simulate(initial, present, batch, device, predict, idx)
    delta = output[:, idx].mean(0) - early
    metrics = score(truth[selected], delta[selected])
    folder.mkdir()
    np.save(folder / "predictions_full.npy", output)
    frame = pd.DataFrame(dict(gene=genes, model_index=idx, mapped=True, in_eval_set=selected,
                              early_mean=early, true_delta=truth, pred_delta=delta))
    frame.to_csv(folder / "gene_delta_compare.csv", index=False)
    curve = [score(truth[selected], change[selected])["score_pct"] for change in means - early]
    curve[-1] = metrics["score_pct"]
    pd.DataFrame({"iteration": range(1, STEPS + 1), "score_pct": curve}).to_csv(
        folder / "trajectory.csv", index=False)
    return dict(metrics, mask_sha256=mask_hash, prediction_sha256=sha(folder / "predictions_full.npy"))


def baseline(initial, present, kind, device):
    if kind == "early_mean":
        value = initial.mean(axis=0, dtype=np.float64)
    elif kind == "scalar":
        x = initial[:, present].astype(float)
        value = np.average(x, weights=np.where(x > 0, .30, .03))
    else:
        raise ValueError(kind)
    target = torch.tensor(value, device=device, dtype=torch.float16)
    return lambda values, measured, mask: target.expand_as(values)


def build_model(select_model, cfg, weights, seed, use_flash):
    key = seed or 20261008
    torch.manual_seed(key)
    torch.cuda.manual_seed_all(key)
    np.random.seed(key)
    model = select_model(copy.deepcopy(cfg))
    if seed == 0:
        model.load_state_dict(weights, strict=True)
    else:
        init_weights_xavier_normal(model)
    digest = model_hash(model)
    if (digest == MODEL_SHA) != (seed == 0):
        raise ValueError("Unexpected scFoundation parameter hash")
    model = model.cuda().eval().half()
    if use_flash:
        enable_flash_encoder(model)
    return model, digest


def load_inputs(dataset, input_root, vocab, expected):
    root = input_root / dataset
    full, panel, time = [root / f for f in ("ExpressionData.csv", "Panel.csv", "PseudoTime.csv")]
    data = prepare(pd.read_csv(full, index_col=0), pd.read_csv(panel, index_col=0), time,
                   vocab, dataset)
    data[-1]["panel_file_sha256"] = sha(panel)
    mismatches = {k: (data[-1].get(k), v) for k, v in expected.items() if data[-1].get(k) != v}
    if mismatches:
        raise ValueError(f"{dataset} differs from the frozen evaluation cohort: {mismatches}")
    return data, {f.name: sha(f) for f in (full, panel, time)}


def run(args):
    root = args.model_dir.resolve()
    vocab_path = root / "OS_scRNA_gene_index.19264.tsv"
    tab = pd.read_csv(vocab_path, sep="\t")
    if not np.array_equal(tab["index"], np.arange(19264)):
        raise ValueError("Wrong scFoundation vocabulary order")
    vocab = tab.gene_name.tolist()
    specs = json.loads(PROTOCOL.read_text())
    datasets = args.datasets or list(specs)
    if len(set(datasets)) != len(datasets) or not set(datasets) <= set(specs):
        raise ValueError("Select distinct dataset names from " + str(list(specs)))
    args.out.mkdir(parents=True, exist_ok=False)
    if not args.check_inputs:
        if not torch.cuda.is_available():
            raise RuntimeError("Full inference requires CUDA")
        torch.set_num_threads(4)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False
        sys.path.insert(0, str(root))
        from load import convertconfig, gatherData
        from pretrainmodels import select_model
        checkpoint = args.checkpoint or root / "models/models.ckpt"
        # Only use the trusted upstream gene checkpoint.
        cp = convertconfig(torch.load(checkpoint, map_location="cpu", weights_only=False)["gene"])
        cfg, weights = cp["config"], cp["model_state_dict"]
        required = dict(seq_len=19266, pad_token_id=103, mask_token_id=102, n_class=104,
                        value_mask_prob=.30, zero_mask_prob=.03)
        if any(cfg.get(k) != v for k, v in required.items()):
            raise ValueError("Unsupported scFoundation gene configuration")
        hashes = {str(f.relative_to(root)): sha(f) for f in
                  [root / "load.py", *sorted((root / "pretrainmodels").glob("*.py"))]}
        hashes["checkpoint"] = sha(checkpoint)
    summaries = []
    for ds in datasets:
        data, files = load_inputs(ds, args.data, vocab, specs[ds])
        out = args.out / ds
        out.mkdir()
        batch = 12 if ds.startswith("mHSC") else 8
        flash = ds != "mHSC-L"
        files.update(vocabulary=sha(vocab_path), runner=sha(__file__),
                     backend=sha(Path(__file__).with_name("scfoundation_backend.py")))
        manifest = dict(dataset=ds, cohort=data[-1], files=files, batch=batch,
                        iterations=STEPS, retention=KEEP, threshold=EPS, flash_encoder=flash,
                        torch=torch.__version__, numpy=np.__version__, pandas=pd.__version__,
                        cuda=torch.version.cuda, mean_calibration=False,
                        mask_probabilities=[.3, .03], mask_seed="1234 + batch_start + step_1based")
        if not args.check_inputs:
            manifest.update(model_files=hashes, gpu=torch.cuda.get_device_name())
        (out / "protocol.json").write_text(json.dumps(manifest, indent=2))
        if args.check_inputs:
            print(ds, data[-1])
            continue
        seen = set()
        runs = []
        for seed in range(11):
            model, digest = build_model(select_model, cfg, weights if not seed else None, seed, flash)
            if digest in seen:
                raise RuntimeError("Repeated model parameters")
            seen.add(digest)
            before = model_hash(model)
            tag = f"random_{seed:02d}" if seed else "pretrained"
            m = save_run(out / tag, data, batch, "cuda",
                         lambda x, present, mask: forward(model, gatherData, x, present, mask))
            if model_hash(model) != before:
                raise RuntimeError("Inference mutated model state")
            del model
            runs.append(dict(condition=tag, seed=seed, model_sha256=digest, **m))
            print(ds, tag, m["score_pct"], flush=True)
        for kind in ("early_mean", "scalar"):
            predict = baseline(data[0], data[1], kind, "cuda")
            runs.append(dict(condition=kind, **save_run(out / kind, data, batch, "cuda", predict)))
        if len({r["mask_sha256"] for r in runs}) != 1:
            raise RuntimeError("Unpaired mask schedules")
        pd.DataFrame(runs).to_csv(out / "runs.csv", index=False)
        trained = runs[0]["score_pct"]
        rand = np.array([r["score_pct"] for r in runs[1:11]])
        summaries.append(dict(dataset=ds, metric=runs[0]["metric"], pretrained=trained,
                              random_mean=rand.mean(), random_sd=rand.std(ddof=1),
                              gap_pp=trained-rand.mean(), random_higher=int((rand > trained).sum()),
                              early_mean=runs[-2]["score_pct"], scalar=runs[-1]["score_pct"]))
    if summaries:
        results = pd.DataFrame(summaries)
        results.to_csv(args.out / "summary.csv", index=False)
        print(results.to_string(index=False))
        print("Macro BA (%)", results.loc[results.metric == "BA",
                                           ["pretrained", "random_mean", "gap_pp"]].mean())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--datasets", nargs="+", help="Default: all six datasets")
    parser.add_argument("--check-inputs", action="store_true", help="CPU cohort check only")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
