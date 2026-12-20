"""Repeat all 16 default labs, 16 checks, 6 builders and frozen CSV replay in temporary storage."""
import argparse
import csv
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from bioml.data import load_proteins, load_study


def command(*args):
    return subprocess.check_output([sys.executable, *map(str, args)], cwd=ROOT, text=True)


def check_assets():
    s = load_study()
    groups = {k: set(s.mouse[v]) for k, v in s.split.items()}
    assert all(a.isdisjoint(b) for a, b in combinations(groups.values(), 2))
    assert [len(g) for g in groups.values()] == [40, 12, 10, 10]
    assert len(set(s.mouse)) == 72 and s.x.shape == (1080, 77)
    assert all(len(set(s.y[s.mouse == g])) == 1 for g in s.mouse)

    # Verify zero shared 8-mers across homology-clustered E. coli protein train/dev split.
    tok, _, _, is_dev, _ = load_proteins()
    tr_k = {tuple(row[i:i + 8]) for row in tok[~is_dev] for i in range(len(row) - 7)}
    dv_k = {tuple(row[i:i + 8]) for row in tok[is_dev] for i in range(len(row) - 7)}
    assert len(tr_k & dv_k) == 0, "Homology leakage detected in ecoli_proteins.npz"

    expected = {
        "mice.csv.gz": "486fe7c754bd425fbced307b55f4677ded3645124987141ab6f9e809355985c4",
        "pbmc_panel.npz": "13578fa80330665f2750a72b52bcea55380e15ca8fec02048c7b3a24507f9745",
        "fold_windows.npz": "4aac31491869b0c50b72c921652c6dead675628c1345faa185cb7ca5288caa4b",
        "NC_000932.1.fa.gz": "8322573c9aa3f6aa63c96bc8d9c54ec9cfb8abcee242b8e87b6a83ee0d3f1a78",
        "NC_001879.2.fa.gz": "db3dd32b7e0a8b5c27cebef67f0a543b0965ed2655ba0281685beb7d1eac6b56",
        "genotypes_chr22.npz": "53bf021bbfdc0c7a2b1387a779408956fc41f0694708516862cb30d2fb931a47",
        "dna_regulatory.npz": "1dfd9f2406860e3d9b42efd264de5e31681c665618ea680f74cd754ca77cf72a",
        "ecoli_proteins.npz": "6d4aada7db5de9ab9ec8c59df23d4296581481ab4ddbcf1651aad575972b9b0a",
        "yeast_counts.npz": "7c834912b8729da39dccd8d2a032130fb2ff70824aeffdeab331b4c395890df1",
    }
    for name, sha in expected.items():
        assert hashlib.sha256((ROOT / "data" / name).read_bytes()).hexdigest() == sha, name


def check_inference(out):
    s = load_study()
    report = json.loads(command("course.py", "final", "--out", out))
    assert len(report["scored_mice"]) == report["calibrated"]["n"] == 10
    with (out / "input.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["mouse", *s.features[::-1]])
        for i in s.split["test"][::-1]:
            writer.writerow([s.mouse[i], *[float(v) if np.isfinite(v) else "" for v in s.x[i, ::-1]]])
    command("course.py", "predict", out / "input.csv", out / "replay.csv", "--out", out)
    with (out / "replay.csv").open() as f, (out / "predictions.csv").open() as g:
        replay, saved = list(csv.DictReader(f)), list(csv.DictReader(g))
    assert [r["mouse"] for r in replay] == [r["mouse"] for r in saved]
    np.testing.assert_allclose(
        [float(r["probability_Ts65Dn"]) for r in replay],
        [float(r["probability_Ts65Dn"]) for r in saved],
        atol=1e-6,
    )
    command("course.py", "predict", ROOT / "data" / "example-panel.csv", out / "example.csv", "--out", out)
    with (out / "example.csv").open() as f:
        assert [r["mouse"] for r in csv.DictReader(f)] == ["example-A"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device", choices=["cpu", "mps", "auto"], default="auto")
    device = p.parse_args().device
    check_assets()
    command("course.py", "doctor")
    assert command("practice/check.py", "--solutions").count("PASS") == 16
    builders = ["trainer", "transformer", "dnacnn", "countvae", "egnn", "lora"]
    with TemporaryDirectory(prefix="bio-ml-check-") as tmp:
        base = Path(tmp)
        records = {}
        for label in [str(i) for i in range(1, 17)] + ["chloroplast"] + builders:
            if label.isdigit():
                argv = ["course.py", "run", label]
            elif label in builders:
                argv = ["practice/build.py", label, "--reference"]
            else:
                argv = ["fieldwork.py", label]
            results = json.loads(command(*argv, "--device", device, "--out", base / label))
            assert results == json.loads((base / label / "metrics.json").read_text())
            records[label] = results["results"]
            print(f"PASS {label} · {results['device']} · {results['seconds']:.2f}s", flush=True)

        assert records["1"]["held_out_mice"]["overlapping_mice"] == 0 < records["1"]["random_rows"]["overlapping_mice"]
        assert records["2"]["directional_error"] < 1e-7
        assert records["4"]["max_top5_pc_ancestry_correlation"] > 0.7
        assert records["4"]["shifted"]["residualized_accuracy"] > records["4"]["shifted"]["raw_accuracy"]
        assert records["5"]["yeast_median_var_to_mean"] > 1.3
        assert records["5"]["yeast_nb_nll"] < records["5"]["yeast_poisson_nll"]
        assert abs(records["5"]["estimated_state_log_rate_ratio"] - records["5"]["analytic_log_rate_ratio"]) < .05
        assert records["6"]["vep_radical_delta_llr"] < records["6"]["vep_conservative_delta_llr"]
        assert records["7"]["rc_max_logit_diff"] < 1e-5
        assert records["7"]["ism_core_to_flank_ratio"] > 1.3
        assert records["8"]["microbatch_max_parameter_error"] < 1e-4
        assert records["8"]["restart_max_parameter_error"] < 1e-5
        assert records["8"]["activation_ckpt_max_grad_error"] < 1e-5
        assert records["9"]["restored_backbone_rmsd_angstrom"] < records["9"]["noisy_backbone_rmsd_angstrom"]
        assert records["10"]["train_cells"] + records["10"]["dev_cells"] == 2700
        assert records["10"]["learned_nats_per_molecule"] < records["10"]["smoothed_observed_nats"]
        assert records["11"]["permutation_max_error"] < 1e-4
        assert records["12"]["learned_top1"] > records["12"]["raw_cosine_top1"]
        assert records["13"]["egnn"]["scalar_invariance_error"] < 1e-4
        assert records["13"]["egnn"]["coord_equivariance_error_angstrom"] < 1e-4
        assert records["14"]["adapter"]["dev_brier"] < records["14"]["full"]["dev_brier"]
        assert records["15"]["active_ucb_best"] > records["15"]["active_greedy_best"]
        assert 0 < records["chloroplast"]["dev_after_exclusion"] < records["chloroplast"]["dev_before_exclusion"]
        check_inference(base / "16")
    print("PASS data integrity, 16 numerical checks, 6 builders, symmetries, homology splits and frozen CSV replay.")


if __name__ == "__main__":
    main()
