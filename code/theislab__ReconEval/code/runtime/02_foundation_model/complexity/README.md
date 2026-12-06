# SE decoder complexity

- **Latent:** 2058.
- **Widths:** 1024, 2048, 4096. **Depths:** 1, 2, 4.
- **Runs:** 27; three repeats; nine reused, 18 additional.
- [run_manifest.csv](https://github.com/theislab/ReconEval/blob/HEAD/runtime/02_foundation_model/complexity/run_manifest.csv): run list.
- [complexity_runtime.csv](https://github.com/theislab/ReconEval/blob/HEAD/runtime/02_foundation_model/measurements/complexity_runtime.csv): timings and processed cells.
- [train_se.sbatch](https://github.com/theislab/ReconEval/blob/HEAD/runtime/02_foundation_model/complexity/submit/train_se.sbatch): training job.

**Time/epoch:** wall time ÷ epochs; includes overhead.

[Plot commands and outputs](https://github.com/theislab/ReconEval/blob/HEAD/runtime/02_foundation_model/README.md)
