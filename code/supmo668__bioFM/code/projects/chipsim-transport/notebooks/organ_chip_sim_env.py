"""organ-chip-sim — the five-verb transport Environment, followed along (R12, Phase A).

A *view* over the `chipsim_transport.env` library, never a second implementation
of it (S7). Every number shown here is produced by `TransportEnv`'s five verbs
(`configure`/`reset`/`step`/`observe`/`score`) and rendered by
`report.render_env_outcome` — the same code any other surface runs — so the
notebook cannot drift into agreeing with an environment that has changed
underneath it, and it cannot show a number the library would refuse.

Phase A scope: the LBM arm is honestly `UNAVAILABLE` (no live molab session is
supplied here), so the on-demand LBM-vs-baseline anchor metric renders as a
non-result rather than a fabricated number. The fallback RDKit arm drives the
whole walkthrough end to end.

Run it:

    uv run --extra notebook marimo edit notebooks/organ_chip_sim_env.py

or, non-interactively (this is what CI runs, so it stays runnable):

    uv run --extra notebook marimo run notebooks/organ_chip_sim_env.py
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
        # organ-chip-sim — the transport Environment

        > **Unratified.** Nothing on this page has been ratified by a
        > principal. It is a live view of the Environment, not a result.

        **What this is.** The five-verb `TransportEnv` driven over one compound
        at a time: `configure` → `reset` → `step` → `observe` → `score`. Each
        verb here calls the real library; nothing is recomputed in the notebook.

        **The source domain is intestinal, not lung.** The anchor corpus is
        Caco-2 and ABCB1 efflux. The parent ChipSim programme targets the lung
        barrier. That gap is stated on every result surface and nothing here
        closes it.

        **Phase A.** No live molab session is supplied, so the Boltz-2 LBM arm
        is `UNAVAILABLE` and the LBM-vs-baseline anchor metric is shown as an
        honest non-result. The fallback RDKit arm runs the whole walkthrough.
        """
    )


@app.cell
def _(mo):
    mo.md(
        """
        ## 1. Inputs

        Pick a candidate compound and the apical dose. The barrier geometry is
        read from the environment's `assumed` config (shown below) — it rescales
        the time axis, it does not change the within-ensemble spread or the
        comparison between arms.
        """
    )


@app.cell
def _(mo):
    # The compound picker and the dose slider: the owner-facing inputs (R12).
    # A free-text SMILES so any candidate structure can be entered; the default
    # is caffeine, a familiar small molecule. This is an INPUT structure, never a
    # measured biological value — `reset` attaches no target to it.
    compound = mo.ui.text(
        value="Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        label="candidate SMILES (compound picker)",
        full_width=True,
    )
    dose = mo.ui.slider(start=1.0, stop=100.0, step=1.0, value=10.0, label="apical dose (µM)")
    mo.vstack([compound, dose])
    return compound, dose


@app.cell
def _(mo):
    from pathlib import Path

    import chipsim_transport
    from chipsim_transport.env.config import EnvConfig

    # configs/ lives at the module root (two levels up from the package file).
    _module_root = Path(chipsim_transport.__file__).resolve().parents[1]

    # Build the config with the real UniProt panel fetch. The LBM arm is not
    # driven in Phase A, so a panel that cannot be resolved (e.g. offline) must
    # not crash the walkthrough: mirror the engine's honest degradation
    # (pipeline.py) and fall back to an environment with the LBM arm UNAVAILABLE.
    config = None
    config_note = ""
    try:
        config = EnvConfig.build(module_root=_module_root)
    except Exception as exc:  # noqa: BLE001 - becomes an honest unavailable arm
        config_note = (
            f"\n\n> The environment config could not be built in this run "
            f"(`{exc}`). The panel fetch is the usual cause offline; the LBM arm "
            "needs it and is UNAVAILABLE regardless in Phase A. Re-run with "
            "network to drive the verbs."
        )

    if config is not None:
        _barrier = config.barrier
        _geom = (
            f"| barrier area | {_barrier.area_cm2} cm² |\n"
            f"| apical volume | {_barrier.volume_apical_ml} mL |\n"
            f"| basolateral volume | {_barrier.volume_basolateral_ml} mL |\n"
            f"| ensemble members (K) | {config.ensemble_size} |\n"
            f"| seed | {config.seed} |"
        )
        _md = f"| setting | value |\n|---|---|\n{_geom}"
    else:
        _md = "_Config unavailable — see note._"

    mo.md(_md + config_note)
    return (config,)


@app.cell
def _(config):
    # configure: pure, no compute. The LBM arm is left out (lbm_arm=None) → the
    # anchor is scored on the fallback arm only, honestly UNAVAILABLE for LBM
    # (Phase A). The corpus and surrogate are the landed anchor pipeline.
    from chipsim_transport.env.environment import TransportEnv

    env = None
    if config is not None:
        env = TransportEnv.configure(config, lbm_arm=None)
    return (env,)


@app.cell
def _(mo):
    mo.md(
        """
        ## 2. reset — featurise the compound and fit the K-member ensemble

        `reset` canonicalises the SMILES (a malformed structure raises rather
        than guessing), fits the bagged surrogate ensemble on the anchor split,
        and fixes this compound's prediction. It is a `@stage`: traced and
        checkpointed, fail-closed.
        """
    )


@app.cell
def _(compound, dose, env, mo):
    reset_state = None
    reset_note = ""
    if env is None:
        reset_note = "_Environment unavailable — see section 1._"
    else:
        try:
            reset_state = env.reset(smiles=compound.value, dose_uM=dose.value)
            reset_note = (
                f"| compound id (canonical) | `{reset_state.compound_id[:48]}` |\n"
                f"| dose | {reset_state.dose_uM:.1f} µM |\n"
                f"| fold vs frozen split | `{reset_state.fold_status}` |\n"
                f"| seed | {reset_state.seed} |\n"
                f"| config digest | `{reset_state.config_digest}` |"
            )
            reset_note = f"| field | value |\n|---|---|\n{reset_note}"
        except Exception as exc:  # noqa: BLE001 - a malformed candidate is shown, not hidden
            reset_note = (
                f"**reset refused this input.**\n\n> {exc}\n\n"
                "A malformed compound raises and emits no prediction (R1)."
            )
    mo.md(reset_note)
    return (reset_state,)


@app.cell
def _(mo):
    mo.md(
        """
        ## 3. observe — the prediction with its within-ensemble uncertainty (U1)

        A pure read: no compute, no trace. The spread is the **within-ensemble**
        SD over the bagged members (U1) — how much equally-valid models of this
        corpus disagree about this compound. It is never the across-seed delta
        spread (U2), and never relabelled "the epistemic uncertainty". This is a
        scoring-free view of the environment.
        """
    )


@app.cell
def _(env, mo, reset_state):
    u1_note = ""
    if env is None or reset_state is None:
        u1_note = "_No episode yet — run reset in section 2._"
    else:
        _obs = env.observe()
        _p = _obs.prediction
        u1_note = (
            "| quantity | mean | within-ensemble SD (U1) |\n"
            "|---|---|---|\n"
            f"| log10 Papp (cm/s) | {_p.log_papp_mean:.4f} | {_p.log_papp_sd:.4f} |\n"
            f"| Papp (cm/s) | {_p.papp_cm_s_mean:.3e} | — |\n"
            f"| efflux propensity | {_p.efflux_propensity_mean:.4f} | "
            f"{_p.efflux_propensity_sd:.4f} |\n\n"
            f"*Uncertainty kind: `{_p.uncertainty_kind}` over {_p.n_members} "
            "bagged members.*"
        )
    mo.md(u1_note)


@app.cell
def _(mo):
    mo.md(
        """
        ## 4. step — advance the two-compartment trajectory

        `step` advances the Transwell ODE over the frozen prediction by reusing
        `sandbox.simulate` verbatim (no second physics implementation, S7). The
        trajectory is a deterministic function of the prediction fixed at reset
        plus (dose, dt, steps), which is what makes the run exactly replayable.
        """
    )


@app.cell
def _(config, env, reset_state):
    import matplotlib.pyplot as plt

    _fig = None
    if env is not None and reset_state is not None:
        # Advance a modest number of display frames to the configured duration.
        _frames = 60
        _dt = max(config.dt_s, config.duration_s / _frames)
        _state = None
        for _ in range(_frames):
            _state = env.step(dt_s=_dt)

        _fig, _ax = plt.subplots(figsize=(7, 3.5))
        _minutes = [t / 60.0 for t in _state.times_s]
        _ax.plot(_minutes, _state.c_apical, label="apical")
        _ax.plot(_minutes, _state.c_basolateral, label="basolateral")
        _ax.set_xlabel("minutes")
        _ax.set_ylabel("concentration (µM)")
        _ax.set_title(f"transport trajectory over {_frames} steps (dt = {_dt:.1f} s)")
        _ax.legend()
        _fig.tight_layout()
    _fig


@app.cell
def _(mo):
    mo.md(
        """
        ## 5. score — the outcome, its U1, the anchor metric, and the limitation

        `score(include_anchor=True)` summarises the trajectory and, on demand,
        runs the frozen-anchor LBM-vs-baseline evaluation. In Phase A the LBM arm
        has no runner, so the harness emits **no delta** and the anchor renders as
        an honest non-result — never a substituted number (R3). The result is
        rendered by `report.render_env_outcome`, the same renderer every result
        surface uses, which refuses to drop the mandatory intestinal→lung
        limitation and refuses any claim beyond the intestinal source domain.
        """
    )


@app.cell
def _(env, mo, reset_state):
    from chipsim_transport.report import render_env_outcome

    score_md = ""
    if env is None or reset_state is None:
        score_md = "_No episode to score — run reset in section 2._"
    else:
        _outcome = env.score(include_anchor=True)
        score_md = render_env_outcome(_outcome)
    mo.md(score_md)


if __name__ == "__main__":
    app.run()
