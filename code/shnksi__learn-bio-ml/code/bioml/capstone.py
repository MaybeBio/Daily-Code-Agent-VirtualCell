"""Freeze on development and calibration mice, then evaluate the saved pipeline."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

from .common import classifier, fit_binary, logits, sigmoid
from .data import DATA, SPLIT_SEED, fit_scaler, load_study, pool, transform
from .uncertainty import bootstrap_brier, summary, temperature


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_model(kind, d):
    return classifier(d, linear=kind in ("prevalence", "linear"))


def freeze(c, candidates="all"):
    path = c.out / "frozen.pt"
    if path.exists():
        raise ValueError("This directory already contains a frozen model. Use --out runs/another-name for a fresh study.")
    s = load_study()
    tr, dv, ca = (s.split[k] for k in ("train", "dev", "cal"))
    scaler = fit_scaler(s.x[tr])
    x = transform(s.x, scaler)
    scores, models = {}, {}
    kinds = ("prevalence", "linear", "mlp") if candidates == "all" else ("prevalence", "linear")
    for name in kinds:
        torch.manual_seed(c.seed)
        model = make_model(name, x.shape[1]).to(c.device)
        if name == "prevalence":
            with torch.no_grad():
                model.weight.zero_()
                mean = s.y[tr].mean()
                model.bias.fill_(float(np.log(mean/(1-mean))))
        else:
            fit_binary(model, x[tr], s.y[tr], c.device, c.steps(16), c.seed)
        z, y, _ = pool(logits(model, x[dv], c.device), s.y[dv], s.mouse[dv])
        scores[name] = summary(z, y, 1)
        models[name] = model
    kind = min(scores, key=lambda k: scores[k]["brier"])
    model = models[kind]
    z, y, _ = pool(logits(model, x[ca], c.device), s.y[ca], s.mouse[ca])
    t = temperature(z, y)
    # A checkpoint contains the training transform and the complete prediction rule.
    torch.save({"kind": kind, "state": model.cpu().state_dict(), "features": s.features,
                "scaler": [torch.from_numpy(a) for a in scaler], "temperature": t,
                "data_sha256": digest(DATA), "split_seed": SPLIT_SEED, "seed": c.seed,
                "test_ids": sorted(set(s.mouse[s.split["test"]].tolist()))}, path)
    return {"dev": scores, "selection_metric": "minimum animal-level Brier score", "selected": kind,
            "calibration_mice": len(y), "temperature": t, "epochs": c.steps(16),
            "artifact": path.name, "artifact_sha256": digest(path)}


def restore(directory):
    package = torch.load(directory / "frozen.pt", map_location="cpu", weights_only=True)
    model = make_model(package["kind"], len(package["features"]))
    model.load_state_dict(package["state"])
    model.eval()
    scaler = tuple(t.numpy() for t in package["scaler"])
    return package, model, scaler


def write_predictions(path, ids, z, temp, truth=None):
    p = sigmoid(z/temp)
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["mouse", "probability_Ts65Dn", "predicted"] + ([] if truth is None else ["observed"]))
        for i, animal in enumerate(ids):
            writer.writerow([animal, float(p[i]), int(p[i] >= .5)] + ([] if truth is None else [int(truth[i])]))


def final(directory):
    path = directory / "frozen.pt"
    run = json.loads((directory / "metrics.json").read_text())
    if digest(path) != run["results"]["artifact_sha256"]:
        raise ValueError("Frozen checkpoint differs from the development record.")
    pkg, model, scaler = restore(directory)
    s = load_study()
    idx = s.split["test"]
    if (pkg["data_sha256"] != digest(DATA) or s.features != pkg["features"] or
            pkg["split_seed"] != SPLIT_SEED or sorted(set(s.mouse[idx].tolist())) != pkg["test_ids"]):
        raise ValueError("Dataset or reserved animals differ from the frozen study.")
    z, y, ids = pool(logits(model, transform(s.x[idx], scaler), "cpu"), s.y[idx], s.mouse[idx])
    t = pkg["temperature"]
    write_predictions(directory / "predictions.csv", ids, z, t, y)
    result = {"scored_mice": ids.tolist(), "frozen_sha256": digest(path), "raw": summary(z, y, 1),
              "calibrated": summary(z, y, t), "brier_95_percentile_bootstrap": bootstrap_brier(sigmoid(z/t), y, 991)}
    (directory / "final.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def predict(directory, source, destination):
    pkg, model, scaler = restore(directory)
    if source.resolve() == destination.resolve():
        raise ValueError("Choose an output file different from the input.")
    with source.open(newline="") as f:
        reader = csv.DictReader(f)
        required = ["mouse", *pkg["features"]]
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
        rows = list(reader)
    if not rows or any(not r["mouse"].strip() for r in rows):
        raise ValueError("Provide measurements and a non-empty mouse ID on every row.")
    x = np.array([[float(r[k]) if r[k].strip() else np.nan for k in pkg["features"]] for r in rows], dtype="float32")
    if np.isinf(x).any() or np.isnan(x).all(axis=1).any():
        raise ValueError("Each row needs finite measurements. Leave individual missing values blank.")
    mice = np.array([r["mouse"] for r in rows])
    z, _, ids = pool(logits(model, transform(x, scaler), "cpu"), np.zeros(len(x)), mice)
    write_predictions(destination, ids, z, pkg["temperature"])
