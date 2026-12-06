"""Regression test for string biological labels versus integer KMeans clusters."""
import json
from pathlib import Path

import numpy as np

from evaluate_real_hd import class_recall


def main():
    rng = np.random.default_rng(0)
    labels = np.repeat(["T cells", "Myeloid", "Fibroblasts"], 100)
    z = np.concatenate([rng.normal(i * 5, 0.5, (100, 4)) for i in range(3)])
    recalls = class_recall(z, labels, seed=0)
    assert set(recalls) == set(labels)
    assert min(recalls.values()) > 0.95, recalls
    out = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled/tests")
    out.mkdir(exist_ok=True)
    report = {"string_label_class_recall": "pass", "recalls": recalls}
    (out / "real_metrics_tests.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
