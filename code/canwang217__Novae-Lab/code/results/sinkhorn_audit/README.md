# Sinkhorn mechanism audit: measured results

**Scope:** synthetic fixed cosine scores; no trained Novae or biological data.
The script ports the three-step scaling and the queue snapshot selector from
Novae v1.0.1, commit `7ec930584b422543abd1679fc873e56db6a0c905`. Float64 arithmetic is used here.

- 10 independently generated score fixtures, each with two 512-row slides
  and eight orthogonal score prototypes. Both slides have unequal class sizes;
  the second has no true cells in modes 6 and 7.
- Compare full support and source-compatible selected support with rho=0.3.
  The selector sees only scores. It does not use truth labels. Queue statistics
  use two half-batches of 256 rows, populated before support selection.
- Compare three Sinkhorn iterations with convergence to maximum marginal
  error below 1e-9. The only difference is iteration count.

## Measurements

- Largest column-mass error after 3 steps: **0.173103**.
- Largest column-mass error at convergence: **9.86e-10**.
- Convergence required **140–190** iterations in these fixtures.
- Under full support, converged OT allocates **25.00%** of soft target mass to the two absent modes on slide 1.
- Under selected support, the corresponding mean is **0.00%**.
- The fixed-score inference rule retains a minimum ARI of **1.000000** and maximum absent-mode prediction fraction **0.00%**.

## What these measurements support

Three scaling steps are an approximation, not an exact balancing guarantee.
Removing unsupported prototypes can prevent assigning *training-target mass*
to absent score modes in this controlled fixture. Uniform soft target mass
also does not force uniform hard argmax frequencies. The inference rule
remains unchanged because its input scores were held fixed by design.

## What they do not establish

This audit does not show that the learned model overcorrects tissue, that more
Sinkhorn iterations improve representation learning, that rare biology is
preserved, or that rho=0.3 is optimal. It has no encoder, learning dynamics,
gene-expression data or biological replicates. Hard-target ARI is a descriptive
diagnostic, not Novae predictive performance. The selected support is a
populated-queue snapshot, not a simulation of its online training trajectory.

## Files and rerun

`metrics.csv` contains all per-seed/slide/support/solver measurements;
`prototype_masses.csv` records each prototype's mass;
`convergence_traces.csv` contains the numerical convergence trace;
`fixture_seed_*.npz` preserves exact inputs. The figure uses seed 0 for the
example distributions and all seeds for absent target mass. Error bars are
not used: every score-seed observation is shown as a dot.

Run from the repository root:

```bash
python scripts/audit_sinkhorn.py --output results/sinkhorn_audit --seeds 10
```
