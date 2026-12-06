"""Demo: simulate one experiment with PyScPrior, cut a few-shot cell-typing task from it, and let CellPFN label the
query cells from 10 labelled cells per class.

    python examples/demo.py --weights weights/cellpfn.safetensors [--device cpu]

The experiment comes from seeds that CellPFN never saw in training. Run from the repository root.
"""
import argparse
import time

from scpfn.evaluate import balanced_accuracy

import pyscprior
from scpfn import CellPFNClassifier

SEEDS = dict(seed=20261116, root_start=900_000_000)  # a stream of experiments outside the training data


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--weights", default="weights/cellpfn.safetensors")
    parser.add_argument("--prior", default="configs/prior/cellular.yaml")
    parser.add_argument("--device", default=None, help="cpu or cuda (default: cuda if available)")
    args = parser.parse_args()

    prior = pyscprior.load_prior(args.prior)
    schedule = pyscprior.TaskSchedule(**SEEDS)
    # the first cell-type task with at least six types and 10 labelled cells per class, from a fully grown experiment
    # whose classes differ in their mean expression programs (the prior's other mechanisms are rare markers and
    # class-specific gene-gene covariance at equal means)
    index = next(i for i in range(384_000, 400_000) if (s := schedule.spec(i)).target_family == "cell_type"
                 and s.support_budget == 10 and s.target_num_classes >= 6 and s.lane == "mean_program")
    spec = schedule.spec(index)

    start = time.perf_counter()
    bank = pyscprior.generate_bank(prior, schedule.bank_spec(index))
    simulated = time.perf_counter() - start
    task = pyscprior.sample_task(bank, spec, "count")
    print(f"simulated one experiment ({bank.counts.shape[0]} donors x {bank.counts.shape[1]} cell types x "
          f"{bank.counts.shape[2]} cells x {bank.counts.shape[3]} genes) in {simulated:.0f} s")
    print(f"task: {task.num_classes} cell types, {len(task.support_y)} labelled cells, {len(task.query_y)} query cells "
          f"from held-out donors, {task.support_x.shape[1]} genes")

    start = time.perf_counter()
    classifier = CellPFNClassifier.from_pretrained(args.weights, device=args.device)
    predicted = classifier.fit(task.support_x, task.support_y).predict(task.query_x)
    print(f"CellPFN on {classifier.device}: balanced accuracy {100 * balanced_accuracy(task.query_y, predicted):.1f}% "
          f"(chance {100 / task.num_classes:.1f}%) in {time.perf_counter() - start:.0f} s")


if __name__ == "__main__":
    main()
