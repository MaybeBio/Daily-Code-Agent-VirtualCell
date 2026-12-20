"""chipsim-transport-poc — the notebook the owner follows along (R9).

This is a *view* over `chipsim_transport.pipeline`, not a second
implementation of it. Every number shown here is produced by the same code the
CLI runs, so the notebook cannot drift into agreeing with a pipeline that has
changed underneath it, and it cannot show a number the pipeline would refuse.

Run it:

    uv run --extra notebook marimo edit notebooks/chipsim_transport_poc.py

or, non-interactively (this is what CI runs, so it stays runnable):

    uv run --extra notebook marimo run notebooks/chipsim_transport_poc.py
"""

import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _(mo):
    mo.md(
        """
        # chipsim-transport-poc

        > **Unratified.** Nothing on this page has been ratified by a
        > principal. It is a live view of a run, not a result.

        **The question.** Does a Boltz-2 ligand-binding-model feature arm beat
        a plain RDKit physicochemical arm at predicting Caco-2 apparent
        permeability and P-gp efflux, by more than the pre-registered null bar?

        **A null is a real answer.** The bar is registered and hash-stamped
        *before* the comparison, and nothing in this pipeline is tuned toward a
        positive delta. If the two arms tie, that is the finding.

        **The source domain is intestinal, not lung.** The corpus is Caco-2.
        The parent ChipSim programme targets the lung barrier. That gap is
        stated in the report and nothing here closes it.
        """
    )


@app.cell
def _(mo):
    mo.md(
        """
        ## 1. Where will the GPU work run?

        molab is the default for every GPU leg it can carry. Vertex is
        escalation only, and only after a measured insufficiency finding — fit,
        finish, or availability — written to the ledger. **Cost alone is never
        a reason to escalate.**
        """
    )


@app.cell
def _(mo):
    from chipsim_transport.runners.molab import MolabRunner

    _health = MolabRunner().probe()

    _note = ""
    if _health.state.value == "terminated":
        _note = (
            "\n\n> A terminated sandbox is a **credential** problem — the stored"
            " pair points at a retired sandbox and the board refreshes it in"
            " Infisical `/dev/molab`. It is **not** an availability finding and"
            " it must not be escalated to Vertex."
        )

    mo.md(
        f"""
        | | |
        |---|---|
        | runner | molab |
        | state | `{_health.state.value}` |
        | usable | `{_health.usable}` |
        | justifies an escalation | `{_health.justifies_finding}` |
        {_note}
        """
    )


@app.cell
def _(mo):
    mo.md(
        """
        ## 2. The corpus

        Two public TDC sets, loaded by the same `ingest` stage the CLI uses.
        Every record carries a `cited` provenance with the verbatim source row.
        No value in this pipeline was written by an agent.

        Keep the cap low while you are exploring — the whole corpus is ~2100
        compounds and the fallback arm featurises all of it in under a minute.
        """
    )


@app.cell
def _(mo):
    limit = mo.ui.slider(
        start=5,
        stop=500,
        step=5,
        value=50,
        label="compounds (5 = the sanity case)",
    )
    limit
    return (limit,)


@app.cell
def _(limit, mo):
    import dataclasses

    from chipsim_transport.obs.checkpoint import CheckpointStore
    from chipsim_transport.obs.stage import StageContext
    from chipsim_transport.pipeline import PipelineConfig, build_split, featurize, ingest

    config = dataclasses.replace(PipelineConfig.default(), limit=limit.value)
    # trace=False keeps the notebook runnable without a W&B key. Flip it to
    # True (or run the CLI) and the same stages trace to wildcard-ml.
    ctx = StageContext(CheckpointStore(config.checkpoint_dir), trace=False)

    records = ingest(config, ctx=ctx)

    mo.md(
        f"**{len(records)} records** over "
        f"**{len({r.compound_id for r in records})} distinct compounds** "
        f"from `{'`, `'.join(config.sources)}`."
    )
    return build_split, config, ctx, featurize, records


@app.cell
def _(mo, records):
    _rows = "\n".join(
        f"| `{r.compound_id[:40]}` | {r.task} | {r.target:.3f} | {r.provenance.kind.value} |"
        for r in records[:10]
    )
    mo.md(
        f"""
        | compound (canonical SMILES) | task | target | provenance |
        |---|---|---|---|
        {_rows}

        *First 10 of {len(records)}. The compound id **is** the canonical
        SMILES: the TDC `Drug_ID` is not unique and using it as a key leaked
        compounds across folds.*
        """
    )


@app.cell
def _(mo):
    mo.md(
        """
        ## 3. The split

        Bemis–Murcko scaffold-disjoint (ml lens M7). No scaffold appears in two
        folds, and the check is re-run at score time, not just at split time —
        a split can be correct when made and corrupted later by a re-ingest.

        **The split is resampled per seed (AM-6).** The harness derives
        `scaffold_split(records, seed=<eval seed>)` for every one of the ≥5 eval
        seeds, so the across-seed spread measures split variance together with
        surrogate variance — the sampling distribution the null bar is
        calibrated against. The fold sizes below are the representative
        `seeds[0]` split, shown for orientation only.
        """
    )


@app.cell
def _(build_split, config, ctx, mo, records):
    split = build_split(records, config=config, ctx=ctx)
    split.assert_scaffold_disjoint(records)

    mo.md(
        f"""
        | fold | compounds |
        |---|---|
        | train | {len(split.train)} |
        | val | {len(split.val)} |
        | held-out | {len(split.held_out)} |

        Scaffold-disjointness re-checked: **passed**.
        """
    )
    return (split,)


@app.cell
def _(mo):
    mo.md(
        """
        ## 4. The two feature arms

        An arm that cannot run reports itself `UNAVAILABLE` **with a reason**
        and carries no numbers at all. It is never filled in with a plausible
        stand-in: an absent arm is not a small effect.
        """
    )


@app.cell
def _(config, ctx, featurize, mo, records):
    blocks = featurize(records, config=config, ctx=ctx)

    _lines = []
    for _name, _b in blocks.items():
        if _b.available:
            _lines.append(f"| `{_name}` | ok | {_b.matrix.shape[1]} features |")
        else:
            _lines.append(f"| `{_name}` | **unavailable** | {_b.reason} |")

    mo.md(
        f"""
        | arm | status | |
        |---|---|---|
        {chr(10).join(_lines)}
        """
    )
    return (blocks,)


@app.cell
def _(mo):
    mo.md(
        """
        ## 5. The comparison

        Scored across ≥5 seeds with the spread reported (ml lens M8). The null
        bar is loaded from its hash-stamped config and verified on every load —
        a bar that moved after registration is refused.

        This step is deliberately **not** checkpointed. Scoring is seconds of
        CPU, and a cached verdict is a stale scientific conclusion.
        """
    )


@app.cell
def _(blocks, config, ctx, mo, records):
    from chipsim_transport.eval.harness import ArmUnavailableError
    from chipsim_transport.pipeline import evaluate

    result = None
    try:
        # AM-6: the harness resamples the scaffold split per seed, so no split
        # is passed in; the split shown in section 3 is the representative
        # seeds[0] split, for fold-size display only.
        result = evaluate(blocks, records, config=config, ctx=ctx)
        _scores_md = "\n".join(
            f"| `{_arm}` | {_metric} | {_s.mean:.4f} | {_s.spread:.4f} |"
            for _arm, _by_metric in result.arms.items()
            for _metric, _s in _by_metric.items()
        )
        _md = f"""
        | arm | metric | mean | spread (SD, ddof=1) |
        |---|---|---|---|
        {_scores_md}
        """
        if result.deltas:
            _md += "\n\n" + "\n".join(
                f"- **{d.metric}**: delta {d.value:+.4f} "
                f"(bar ±{d.null_bar.threshold(d.spread):.4f}) → **{d.verdict}**"
                for d in result.deltas
            )
        else:
            _md += (
                "\n\n**No delta.** An arm did not run, and no number is"
                " substituted for one that is absent."
            )
    except ArmUnavailableError as exc:
        _md = (
            f"**The comparison could not be scored.**\n\n> {exc}\n\n"
            "This is reported, not worked around."
        )

    mo.md(_md)
    return (result,)


@app.cell
def _(mo):
    mo.md(
        """
        ## 6. The transport sandbox

        A two-compartment Transwell model stepped over the surrogate. Mass is
        conserved to 1e-6 and the explicit-Euler step is guarded, so an
        unstable `dt` raises rather than quietly producing a pretty curve.

        The geometry is `assumed` with stated widths — it rescales the time
        axis, it does not change the comparison between arms.
        """
    )


@app.cell
def _(mo):
    papp_log = mo.ui.slider(start=-7.0, stop=-4.0, step=0.1, value=-5.5, label="log10 Papp (cm/s)")
    efflux = mo.ui.slider(start=0.0, stop=1.0, step=0.05, value=0.3, label="efflux")
    mo.hstack([papp_log, efflux])
    return efflux, papp_log


@app.cell
def _(config, efflux, papp_log):
    import matplotlib.pyplot as plt

    from chipsim_transport.sandbox.barrier import load_barrier
    from chipsim_transport.sandbox.transport import simulate

    _barrier = load_barrier(config.module_root / "configs" / "barrier.yaml")
    _trace = simulate(
        10.0**papp_log.value,
        efflux.value,
        _barrier,
        dose_uM=10.0,
        duration_s=7200.0,
        dt_s=1.0,
    )
    _trace.assert_mass_conserved()

    _fig, _ax = plt.subplots(figsize=(7, 3.5))
    _minutes = [t / 60.0 for t in _trace.times_s]
    _ax.plot(_minutes, _trace.c_apical, label="apical")
    _ax.plot(_minutes, _trace.c_basolateral, label="basolateral")
    _ax.set_xlabel("minutes")
    _ax.set_ylabel("concentration (µM)")
    _ax.set_title(
        f"log10 Papp = {papp_log.value:.1f}, efflux = {efflux.value:.2f} "
        f"(mass conserved; equilibrium fraction "
        f"{_trace.equilibrium_fraction:.3f})"
    )
    _ax.legend()
    _fig.tight_layout()
    _fig


@app.cell
def _(mo):
    mo.md(
        """
        ## 7. The report

        Rendered by `report.render_report` — the same function the CLI calls.
        It refuses to render a synthetic feature block, refuses to drop a
        required section, and refuses any claim beyond the intestinal source
        domain.
        """
    )


@app.cell
def _(blocks, mo, records, result, split):
    from chipsim_transport.report import render_report

    if result is None:
        _text = "_No result to report — see section 5._"
    else:
        _text = render_report(
            result,
            blocks=blocks,
            corpus_size=len(records),
            split=split,
        )
    mo.md(_text)


if __name__ == "__main__":
    app.run()
