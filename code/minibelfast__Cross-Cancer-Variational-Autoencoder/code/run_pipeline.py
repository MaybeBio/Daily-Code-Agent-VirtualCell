"""Unified entry points for the CC-VAE analysis repository."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(os.environ.get("SCBATCH_ROOT", "/mnt/data3/STrnaseq/script/SCbatch"))
SRC = ROOT / "revision2_disentangled" / "src"
PYTHON = os.environ.get("CC_VAE_PYTHON", sys.executable)
FOUNDATION_PYTHON = os.environ.get("CC_VAE_FOUNDATION_PYTHON", PYTHON)


def run(script, *args, python=PYTHON, cwd=SRC):
    command = [python, str(SRC / script), *map(str, args)]
    print("RUN", " ".join(command), flush=True)
    subprocess.run(command, check=True, cwd=cwd)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["test", "quickstart", "original-baseline", "original-ablations",
                                         "original-extended", "spatial-all", "spatial-maps",
                                         "resolution-stability", "validate", "build"])
    parser.add_argument("--organs", default="2,3,4")
    parser.add_argument("--replicates", default="0,1,2")
    args = parser.parse_args()
    organs = [int(x) for x in args.organs.split(",")]
    if args.step == "test":
        subprocess.run([PYTHON, "-m", "pytest", "-q", "tests"], check=True,
                       cwd=Path(__file__).resolve().parent)
    elif args.step == "quickstart":
        subprocess.run([PYTHON, "examples/quickstart.py", "--epochs", "12",
                        "--output", "examples/output"], check=True,
                       cwd=Path(__file__).resolve().parent)
    elif args.step == "original-baseline":
        for organ in organs:
            run("run_original_figure2_baseline.py", "--organs", organ, "--replicates", args.replicates)
    elif args.step == "original-ablations":
        for organ in organs:
            run("run_original_figure2_ablation4.py", "--organs", organ, "--replicates", args.replicates)
    elif args.step == "original-extended":
        for organ in organs:
            for model in ["scgpt", "geneformer"]:
                run("run_foundation_grid.py", model, "--organs", organ,
                    "--replicates", args.replicates, python=FOUNDATION_PYTHON)
            for model in ["seurat", "scanvi", "scpoli"]:
                run("run_other_models_grid.py", model, "--organs", organ, "--replicates", args.replicates)
        run("evaluate_scib_saved.py", "--folder", "both")
        run("plot_extended_figure2.py")
    elif args.step == "spatial-all":
        subprocess.run(["bash", str(SRC / "run_spatial_all_models_pipeline.sh")], check=True, cwd=SRC)
    elif args.step == "spatial-maps":
        run("plot_spatial_domain_maps.py")
    elif args.step == "resolution-stability":
        run("run_resolution_stability.py")
    elif args.step == "validate":
        run("validate_analysis.py")
    elif args.step == "build":
        subprocess.run([PYTHON, "-m", "build", "--no-isolation"],
                       check=True, cwd=Path(__file__).resolve().parent)
    print(f"DONE {args.step}", flush=True)


if __name__ == "__main__":
    main()
