"""R6 — publishable evidence, with the transfer limit stated and a null framed as a result.

Three things this module refuses to produce, each corresponding to a way the POC
could end up making a claim it has not earned:

1. **A report built on synthetic features.** Fixtures exist so the pipeline can
   be tested without a GPU; if one ever reaches the renderer, the output would
   be a comparison of invented numbers that looks exactly like a real one.
2. **A report missing its limitations.** The intestinal-source / lung-target gap
   is the single most important caveat in this workstream -- the parent
   programme is about the lung and this corpus is not -- and R6 requires it be
   stated, not implied. The renderer checks its own output for the section and
   raises if it is absent, so the guard survives future edits to the template.
3. **A null dressed up as a trend.** A delta inside the pre-registered band is
   reported as a null in those words, with the bar that produced the verdict
   shown beside it.

On the third: the PVR is explicit that *a null finding is an accepted,
publishable outcome* and that we must not tune toward a positive delta. So the
null branch of this template is written with as much care as the positive one,
and says what the null *establishes* -- that an LBM arm's features did not
improve on cheap physicochemical descriptors for this endpoint, on this corpus,
at this sample size -- rather than apologising for an absence.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from chipsim_transport.eval.harness import SyntheticDataError
from chipsim_transport.eval.nullbar import VERDICT_NEGATIVE, VERDICT_NULL, VERDICT_POSITIVE

if TYPE_CHECKING:
    from collections.abc import Mapping

    from chipsim_transport.corpus.split import Split
    from chipsim_transport.env.outcome import TransportOutcome
    from chipsim_transport.eval.harness import Delta, EvalReport
    from chipsim_transport.features.base import FeatureBlock


class ReportError(RuntimeError):
    """The report would be missing something it is required to state."""


LIMITATION_HEADING = "## Limitations"
RESULTS_HEADING = "## Results"
METHOD_HEADING = "## Method"
PROVENANCE_HEADING = "## Data and provenance"

REQUIRED_SECTIONS: tuple[str, ...] = (
    METHOD_HEADING,
    PROVENANCE_HEADING,
    RESULTS_HEADING,
    LIMITATION_HEADING,
)

#: Phrases that would constitute a claim beyond the intestinal source domain.
#: Checked against the rendered text, because the limitation section is only
#: worth anything if the rest of the report does not quietly contradict it.
FORBIDDEN_CLAIMS: tuple[str, ...] = (
    "lung permeability",
    "clinical efficacy",
    "in patients",
    "predicts lung",
)


def render_report(
    result: EvalReport,
    *,
    blocks: Mapping[str, FeatureBlock],
    corpus_size: int,
    split: Split,
    title: str = "chipsim-transport-poc — LBM vs fallback on Caco-2 transport",
) -> str:
    """Render the results document.

    Raises:
        SyntheticDataError: any block is synthetic.
        ReportError: a required section would be absent, or the body makes a
            claim beyond the intestinal source domain.
    """
    for block in blocks.values():
        if block.synthetic:
            raise SyntheticDataError(
                f"arm {block.arm!r} carries synthetic features. Synthetic data may "
                "reach a test and may never reach a result -- rendering it would "
                "publish invented numbers in the shape of a finding"
            )

    parts = [
        f"# {title}",
        "",
        "> **Unratified.** This document states findings that a principal has not",
        "> ratified. It is labelled unratified in place, where a reader meets it.",
        "",
        _method(result, blocks),
        _provenance(corpus_size, split),
        _results(result),
        _limitations(result),
    ]
    text = "\n".join(parts)

    missing = [s for s in REQUIRED_SECTIONS if s not in text]
    if missing:
        raise ReportError(
            f"the report is missing required section(s): {missing}. The limitations "
            "section in particular is required by R6 -- the intestinal-source / "
            "lung-target gap is stated, never implied"
        )

    lowered = text.lower()
    offending = [c for c in FORBIDDEN_CLAIMS if c in lowered]
    if offending:
        raise ReportError(
            f"the report makes claim(s) beyond the intestinal source domain: "
            f"{offending}. A limitations section is worth nothing if the body "
            "contradicts it"
        )

    return text


def render_env_outcome(
    outcome: TransportOutcome,
    *,
    title: str = "chipsim-transport — transport Environment outcome",
) -> str:
    """Render a single `TransportOutcome` as a thin result surface.

    Reuses this module's R6 discipline rather than inventing a second one: the
    within-ensemble uncertainty (U1) is labelled as such, the mandatory
    intestinal->lung limitation is carried from the outcome and the rendered
    text is self-checked for it, a null anchor delta is framed as a
    method-validation contribution (via the same `_verdict_prose`), and an
    absent anchor substitutes no number.

    Raises:
        ReportError: the limitation section would be absent from the output, the
            outcome's limitation does not state the intestinal->lung transfer
            gap (R2), or the body makes a claim beyond the intestinal source
            domain.
    """
    pred = outcome.prediction

    parts = [
        f"# {title}",
        "",
        "> **Unratified.** This document states a finding that a principal has not",
        "> ratified. It is labelled unratified in place, where a reader meets it.",
        "",
        "## Prediction (within-ensemble uncertainty, U1)",
        "",
        (
            f"The spread below is the **within-ensemble** SD over "
            f"{pred.n_members} bagged members ({pred.uncertainty_kind}) — how much "
            "equally-valid models of this corpus disagree about this compound. It is "
            "U1, never the across-seed delta spread (U2), and never 'the epistemic "
            "uncertainty'."
        ),
        "",
        "| quantity | mean | within-ensemble SD |",
        "|---|---|---|",
        f"| log10 Papp (cm/s) | {pred.log_papp_mean:.4f} | {pred.log_papp_sd:.4f} |",
        f"| Papp (cm/s) | {pred.papp_cm_s_mean:.3e} | — |",
        (
            f"| efflux propensity | {pred.efflux_propensity_mean:.4f} | "
            f"{pred.efflux_propensity_sd:.4f} |"
        ),
        "",
        "## Transport outcome",
        "",
        f"- Equilibrium fraction: {outcome.equilibrium_fraction:.4f}",
        f"- Basolateral exposure (AUC): {outcome.basolateral_exposure:.4g}",
        f"- Seed: {outcome.seed}; config digest: `{outcome.config_digest}`",
        "",
        _env_anchor(outcome.anchor_delta),
        LIMITATION_HEADING,
        "",
        outcome.limitation.strip(),
        "",
    ]
    text = "\n".join(parts)

    if LIMITATION_HEADING not in text:
        raise ReportError(
            "the env-outcome report is missing its limitations section. R6 requires "
            "the intestinal-source / lung-target gap be stated, never implied"
        )

    lowered = text.lower()
    if "intestinal" not in lowered or "lung" not in lowered:
        raise ReportError(
            "the outcome's limitation does not state the intestinal->lung transfer "
            "gap (R2). A non-empty limitation that omits the one caveat this "
            "workstream exists to flag is not a limitation; the result surface refuses "
            "to render without it"
        )

    offending = [c for c in FORBIDDEN_CLAIMS if c in lowered]
    if offending:
        raise ReportError(
            f"the env-outcome report makes claim(s) beyond the intestinal source "
            f"domain: {offending}. A limitation is worth nothing if the body "
            "contradicts it"
        )

    return text


def _env_anchor(delta: Delta | None) -> str:
    """The LBM-vs-fallback anchor block, or an honest non-result when absent."""
    if delta is None:
        return (
            "## Anchor (LBM vs fallback)\n"
            "\n"
            "The LBM-vs-baseline anchor comparison is **not available** in this "
            "run: the LBM arm is UNAVAILABLE (no live molab session). No delta is "
            "substituted — an absent arm is a non-result, not a small effect.\n"
        )

    bar = delta.null_bar.threshold(delta.spread)
    return "\n".join(
        [
            "## Anchor (LBM vs fallback)",
            "",
            (
                f"**{delta.metric}**: {delta.value:+.4f} "
                f"(pooled across-seed spread {delta.spread:.4f}; "
                f"pre-registered bar ±{bar:.4f} = "
                f"{delta.null_bar.sd_multiple}×SD) → **{delta.verdict}**"
            ),
            "",
            _verdict_prose(delta.verdict, delta.metric),
            "",
        ]
    )


def _method(result: EvalReport, blocks: Mapping[str, FeatureBlock]) -> str:
    lines = [
        METHOD_HEADING,
        "",
        "Two feature arms over one corpus and one scaffold-disjoint split:",
        "",
        "- **fallback** — RDKit physicochemical descriptors (CPU, no spend).",
        "- **lbm** — Boltz-2 affinity/confidence features over a fixed transporter",
        "  panel anchored on P-glycoprotein (ABCB1).",
        "",
        "A transport surrogate is trained on each arm and a two-compartment",
        "Transwell sandbox is stepped over it. The reported comparison is the",
        (
            f"held-out delta across {len(result.seeds)} seeds "
            f"(seeds {', '.join(str(s) for s in result.seeds)}), with its spread."
        ),
        "",
    ]
    for arm, block in sorted(blocks.items()):
        if block.available:
            lines.append(f"- `{arm}`: {block.matrix.shape[1]} features.")
        else:
            lines.append(f"- `{arm}`: **not run** — {block.reason}")
    lines.append("")
    return "\n".join(lines)


def _provenance(corpus_size: int, split: Split) -> str:
    sizes = split.sizes
    return "\n".join(
        [
            PROVENANCE_HEADING,
            "",
            f"{corpus_size} records over {sum(sizes.values())} distinct compounds, from the",
            "two public TDC sets (`Caco2_Wang`, `pgp_broccatelli`; CC BY 4.0). Every",
            "record is `cited` to its loader with a verbatim source row. No value in",
            "this pipeline was written by an agent.",
            "",
            (
                f"Split (Bemis–Murcko scaffold-disjoint): train {sizes['train']}, "
                f"val {sizes['val']}, held-out {sizes['held_out']}."
            ),
            "",
        ]
    )


def _results(result: EvalReport) -> str:
    lines = [RESULTS_HEADING, ""]

    if result.unavailable:
        lines += [
            "**This run is incomplete, and says so rather than substituting a value.**",
            "",
        ]
        for arm, reason in sorted(result.unavailable.items()):
            lines.append(f"- `{arm}` did not run: {reason}")
        lines += [
            "",
            "No delta is reported for an arm that did not run. An absent arm is not a",
            "small effect; substituting any number for it would be fabrication.",
            "",
        ]

    for arm, metrics in sorted(result.arms.items()):
        lines.append(f"### `{arm}`")
        lines.append("")
        lines.append("| metric | mean | spread (SD, ddof=1) | seeds |")
        lines.append("|---|---|---|---|")
        for metric, score in sorted(metrics.items()):
            lines.append(
                f"| {metric} | {score.mean:.4f} | {score.spread:.4f} | {len(score.per_seed)} |"
            )
        lines.append("")

    if not result.deltas:
        lines += ["No arm-vs-arm delta was computed in this run.", ""]
        return "\n".join(lines)

    lines += ["### Delta (lbm − fallback)", ""]
    for delta in result.deltas:
        bar = delta.null_bar.threshold(delta.spread)
        lines += [
            (
                f"**{delta.metric}**: {delta.value:+.4f} "
                f"(pooled spread {delta.spread:.4f}; "
                f"pre-registered bar ±{bar:.4f} = "
                f"{delta.null_bar.sd_multiple}×SD) → **{delta.verdict}**"
            ),
            "",
            _verdict_prose(delta.verdict, delta.metric),
            "",
        ]
    return "\n".join(lines)


def _verdict_prose(verdict: str, metric: str) -> str:
    if verdict == VERDICT_NULL:
        return (
            "This is a **null result**, and it is reported as a result rather than as "
            "an absence. The delta falls inside the band that was registered before "
            "any trial was scored, so it is not distinguishable from run-to-run noise. "
            "What that establishes: on this corpus, at this sample size, for this "
            f"endpoint ({metric}), the LBM arm's features did not improve on cheap "
            "physicochemical descriptors. That is a usable finding about LBM transfer "
            "to transport endpoints — it is not a failed experiment, and it was not "
            "tuned toward a positive delta."
        )
    if verdict == VERDICT_POSITIVE:
        return (
            "The delta exceeds the pre-registered bar in the favourable direction. "
            "Note the scope: this is evidence about a held-out scaffold split of an "
            "intestinal Caco-2 corpus, and nothing more — see Limitations."
        )
    if verdict == VERDICT_NEGATIVE:
        return (
            "The delta exceeds the pre-registered bar in the *unfavourable* direction: "
            "the LBM arm performed worse than the cheap baseline. Reported plainly, "
            "since a result that embarrasses the expensive arm is still a result."
        )
    return ""


def _limitations(result: EvalReport) -> str:
    lines = [
        LIMITATION_HEADING,
        "",
        "**Intestinal source domain, not the lung.** The corpus is Caco-2 — an",
        "intestinal epithelial line. The parent ChipSim programme targets the lung",
        "barrier. Nothing here transfers to lung tissue without evidence this study",
        "does not contain, and no claim in this document should be read as being about",
        "lung tissue. This gap is the reason the pivot was framed as a",
        "method-validation POC rather than as a lung result.",
        "",
        "**A surrogate, not molecular dynamics.** The sandbox is a time-evolving",
        "two-compartment model stepped over a learned surrogate. It is not",
        "multi-body molecular dynamics, and its efflux term",
        "(`flux × (1 − efflux_propensity)`) is a stated modelling choice with the",
        "right qualitative behaviour, not a quantity calibrated against measured",
        "efflux ratios — calibrating it would need bidirectional data this scope",
        "excludes.",
        "",
        "**Barrier geometry is assumed.** The Transwell area and volumes are",
        "`assumed` with stated widths, not taken from a specific protocol. They",
        "rescale the time axis; they do not change the comparison between arms.",
        "",
        "**Sample size.** ~900 permeability and ~1200 efflux compounds. A null at",
        "this size does not exclude a small effect; it bounds one.",
        "",
    ]
    if result.unavailable:
        lines += [
            "**An arm did not run in this report.** The comparison this POC exists to",
            "make is not available from this run, and no part of this document should",
            "be read as having made it.",
            "",
        ]
    return "\n".join(lines)
