"""Plain data preparation for the Streamlit app (no Streamlit imports, unit-tested)."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field

from src.pipelines.render import coverage_warning
from src.pipelines.schemas import (
    RELATIONSHIPS,
    ModelPredictions,
    PredictedGene,
    ResearchReport,
)

POSITIVE = "Positive residual (+)"
NEGATIVE = "Negative residual (−)"
#: What a signed token means when nothing records a quantity for its sign to be relative to:
#: an ordering and a split, not a direction of regulation against any baseline.
POSITIVE_TOKEN = "Positive token (+)"
NEGATIVE_TOKEN = "Negative token (−)"
STAGE_LABELS = {
    "retrieving": "Searching Europe PMC and ranking papers…",
    "generating": "Waiting for Gemini (this can take several minutes)…",
    "validating": "Checking citations, excerpts and genes…",
}


def event_label(kind: str, info: dict) -> str | None:
    """The status line for one pipeline progress event, from what actually happened."""
    if kind == "search":
        return f"Searching Europe PMC: query {info['query_no']} of {info['queries']}…"
    if kind == "embedding":
        return (
            f"Embedding {info['papers']} abstracts from query {info['query_no']} of "
            f"{info['queries']} (EmbeddingGemma on CPU)…"
        )
    if kind == "ranking":
        return f"Ranking {info['papers']} papers against {info['texts']} ranking texts…"
    if kind == "gemini_request":
        n = info.get("request", 1)
        return "Waiting for Gemini…" if n == 1 else f"Waiting for Gemini (request {n})…"
    if kind == "generating" and info.get("attempt", 1) > 1:
        return "Gemini's reply did not match the report format; asking once more…"
    if kind == "validating":
        return f"Checking citations, excerpts and genes against {info['evidence']} papers…"
    return None


LABELING_NOTE = (
    "Evidence labels (supports, contradicts, contextual, inconclusive) are the LLM's "
    "judgment and are not independently verified. A verified excerpt shows that the paper "
    "says it, not that it supports the claim."
)


# ----------------------------------------------------------------------------- prediction


def direction_labels(selection=None) -> tuple[str, str]:
    """The (positive, negative) labels for one prediction's signed tokens.

    These are the labels a chart axis, a legend, a tooltip and a table cell carry, so they
    have to say what the sign of *this* prediction's token is relative to. The reference run
    keeps its released wording. An imported artifact gets the quantity its own manifest
    records; where it records none -- no decoder, or a decoded quantity whose sign a token
    does not describe -- the labels say "token", because a sign with no stated reference
    orders and separates the genes and claims nothing about regulation.
    """
    if selection is None or getattr(selection, "manifest", None) is None:
        return POSITIVE, NEGATIVE
    if not selection.direction_reference_known:
        return POSITIVE_TOKEN, NEGATIVE_TOKEN
    quantity = decoded_quantity(selection)
    if quantity.field == "lfc":
        return "Positive log2 fold change (+)", "Negative log2 fold change (−)"
    if quantity.field == "residual":
        return POSITIVE, NEGATIVE
    return POSITIVE_TOKEN, NEGATIVE_TOKEN


def direction_label(gene: PredictedGene, labels: tuple[str, str] = (POSITIVE, NEGATIVE)) -> str:
    return labels[0] if gene.direction == "up" else labels[1]


def token_rows(
    predictions: ModelPredictions, labels: tuple[str, str] = (POSITIVE, NEGATIVE)
) -> list[dict]:
    """Ranked signed tokens: the model's primary output, labelled as ``labels`` says."""
    return [
        {
            "rank": g.rank,
            "token": g.signed,
            "gene": g.symbol,
            "direction": direction_label(g, labels),
        }
        for g in predictions.genes
    ]


@dataclass(frozen=True)
class DecodedQuantity:
    """Which decoded number an imported artifact actually hands the application, and what to
    call it.

    The manifest's ``decoded_values_representation`` says what the artifact's file holds; it
    is not always what reaches the prediction schema. Expression values with a baseline reach
    it as a residual, and an absolute expression level with no baseline does not reach it at
    all, because the schema carries a log2 fold change and a residual and nothing else. A
    label taken from the manifest alone would therefore write "expression" over a column of
    expression-minus-baseline residuals.
    """

    #: ``"lfc"`` or ``"residual"``: the field on a ranked gene holding the plotted number.
    #: ``""`` when no decoded number reaches the application.
    field: str
    #: The column heading, chart axis title and tooltip label for that number.
    label: str
    #: What the number is relative to, as the artifact records it. May be empty.
    reference: str
    #: Why there is nothing to plot, when there is nothing. Empty otherwise.
    unavailable: str = ""

    @property
    def available(self) -> bool:
        return not self.unavailable


def decoded_quantity(selection) -> DecodedQuantity:
    """What an imported artifact's decoded numbers are, as the application receives them."""
    manifest = selection.manifest
    decoder = manifest.decoder if manifest is not None else None
    reference = decoder.baseline_description if decoder is not None else ""
    if manifest is None or not selection.decoded_values_available:
        return DecodedQuantity(
            field="",
            label="",
            reference=reference,
            unavailable=(
                "No decoded magnitudes are available for this artifact. It records signed "
                "gene tokens only. No magnitude chart, table or ranking is shown, because "
                "there is no magnitude to show — not because one failed to load."
            ),
        )
    representation = manifest.decoded_values_representation
    has_baseline = any(f.role == "baseline" for f in manifest.files)
    if representation == "log2_fold_change":
        return DecodedQuantity(field="lfc", label="log2 fold change", reference=reference)
    if representation == "residual":
        return DecodedQuantity(field="residual", label="residual", reference=reference)
    if representation == "expression" and has_baseline:
        # The loader subtracts the recorded baseline, so what arrives is a residual. Calling
        # it "expression" would label a difference as a level.
        return DecodedQuantity(
            field="residual",
            label="expression minus recorded baseline (residual)",
            reference=reference,
        )
    if representation == "expression":
        return DecodedQuantity(
            field="",
            label="absolute expression",
            reference=reference,
            unavailable=(
                "This artifact records absolute expression levels and no baseline. The "
                "prediction schema the application works with carries a log2 fold change "
                "and a residual against a baseline, and an absolute level is neither, so "
                "the recorded values are not represented in it and none is shown. They are "
                "not missing from the artifact; they are not expressible here."
            ),
        )
    return DecodedQuantity(
        field="",
        label="",
        reference=reference,
        unavailable=(
            "This artifact does not state what its decoded values represent, so no "
            "quantity can be named or plotted."
        ),
    )


def _agrees(value: float | None, gene: PredictedGene) -> bool | None:
    if value is None:
        return None
    return (value > 0) == (gene.direction == "up")


def decoded_rows(predictions: ModelPredictions) -> list[dict]:
    """Experimental decoded values per token, with the two sign checks kept separate."""
    return [
        {
            "rank": g.rank,
            "token": g.signed,
            "gene": g.symbol,
            "residual": g.residual,
            "residual_matches_token": _agrees(g.residual, g),
            "lfc": g.lfc,
            "lfc_matches_token": _agrees(g.lfc, g),
        }
        for g in predictions.genes
    ]


@dataclass
class DecoderSummary:
    total: int
    residual_known: int
    residual_disagree: int
    lfc_known: int
    lfc_disagree: int


def decoder_summary(predictions: ModelPredictions) -> DecoderSummary:
    rows = decoded_rows(predictions)
    res = [r["residual_matches_token"] for r in rows if r["residual_matches_token"] is not None]
    lfc = [r["lfc_matches_token"] for r in rows if r["lfc_matches_token"] is not None]
    return DecoderSummary(
        total=len(rows),
        residual_known=len(res),
        residual_disagree=sum(not x for x in res),
        lfc_known=len(lfc),
        lfc_disagree=sum(not x for x in lfc),
    )


def top_lfc_rows(predictions: ModelPredictions) -> list[dict]:
    tokens = {g.symbol: g.signed for g in predictions.genes}
    return [
        {"gene": t.symbol, "lfc": t.lfc, "cellgemma_token": tokens.get(t.symbol, "")}
        for t in predictions.top_abs_lfc
    ]


def same_tokens(a: ModelPredictions, b: ModelPredictions) -> bool:
    return [g.signed for g in a.genes] == [g.signed for g in b.genes]


# ----------------------------------------------------------------------------- publications


@dataclass
class Citation:
    relationship: str
    statement: str
    quotes: list[str]


@dataclass
class PublicationCard:
    evidence_id: str
    title: str
    meta: str
    links: dict[str, str]
    score: float
    found_by: list[str]
    contrary_probe: bool
    abstract: str
    citations: list[Citation] = field(default_factory=list)
    cited_elsewhere: list[str] = field(default_factory=list)

    @property
    def cited(self) -> bool:
        return bool(self.citations or self.cited_elsewhere)


def _links(e) -> dict[str, str]:
    links = {"Europe PMC": e.url}
    if e.pmid:
        links["PubMed"] = f"https://pubmed.ncbi.nlm.nih.gov/{e.pmid}/"
    if e.pmcid:
        links["PMC"] = f"https://pmc.ncbi.nlm.nih.gov/articles/{e.pmcid}/"
    if e.doi:
        links["DOI"] = f"https://doi.org/{e.doi}"
    return links


def publication_cards(report: ResearchReport) -> list[PublicationCard]:
    cards = []
    for e in report.evidence:
        citations = []
        for item in report.published_evidence:
            quotes = [x.quote for x in item.excerpts if x.evidence_id == e.evidence_id]
            if quotes:
                citations.append(Citation(item.relationship, item.statement, quotes))
        elsewhere = [
            f"interpretation {n + 1}"
            for n, i in enumerate(report.interpretations)
            if e.evidence_id in i.evidence_ids
        ] + [
            f"hypothesis {n + 1}"
            for n, h in enumerate(report.hypotheses)
            if e.evidence_id in h.evidence_ids
        ]
        meta = " · ".join(x for x in (e.authors.rstrip("."), e.journal, str(e.year or "")) if x)
        found = sorted(e.scores, key=e.scores.get, reverse=True)
        cards.append(
            PublicationCard(
                evidence_id=e.evidence_id,
                title=e.title,
                meta=meta,
                links=_links(e),
                score=e.best_score,
                found_by=found,
                contrary_probe=any(label.startswith("contrary:") for label in found),
                abstract=e.abstract,
                citations=citations,
                cited_elsewhere=elsewhere,
            )
        )
    return cards


# ----------------------------------------------------------------------------- warnings


@dataclass
class Notice:
    level: str  # "error", "warning" or "info"
    text: str


def report_notices(report: ResearchReport) -> list[Notice]:
    out: list[Notice] = []
    coverage = coverage_warning(report.retrieval)
    if coverage:
        out.append(Notice("warning", coverage))
    g = report.generation
    if report.status == "llm_error":
        out.append(Notice("error", f"The LLM call failed: {g.error if g else 'unknown error'}"))
    elif report.status == "invalid_output":
        out.append(
            Notice("error", "The LLM did not return valid structured output after retrying.")
        )
    elif report.status == "insufficient_evidence":
        out.append(Notice("warning", "No publications were retrieved; the LLM was not called."))
    if report.evidence_sufficiency != "sufficient" and report.status == "complete":
        out.append(Notice("warning", f"Evidence was rated {report.evidence_sufficiency}."))
    counts = report.validation.relationship_counts
    if report.evidence and not (counts.get("contradicts") or counts.get("inconclusive")):
        out.append(
            Notice(
                "warning",
                "No contradicting or inconclusive evidence was reported; this does not "
                "show that none exists.",
            )
        )
    v = report.validation
    if v.items_dropped:
        out.append(
            Notice(
                "warning",
                f"{v.items_dropped} evidence item(s) were removed: no excerpt could be "
                "verified in the cited abstract.",
            )
        )
    other = [i for i in v.issues if i.action != "dropped_item"]
    if other:
        out.append(Notice("warning", f"{len(other)} citation or gene reference(s) were corrected."))
    for err in report.retrieval.errors:
        out.append(Notice("warning", err))
    out.append(Notice("info", LABELING_NOTE))
    return out


def relationship_counts(report: ResearchReport) -> dict[str, int]:
    counts = report.validation.relationship_counts
    return {r: counts.get(r, 0) for r in RELATIONSHIPS}


# ----------------------------------------------------------------------------- session


def request_key(question: str, settings: dict, prediction: str = "") -> str:
    """Identifies a generation request, so the same request is not sent twice.

    ``prediction`` is the selected prediction's ``cache_digest()``: the verified artifact
    identity plus every other field that can change the report. Without it the same
    question and settings would key one session slot for two different experiments, and
    switching predictions would show the first one's report under the second one's banner.
    An empty value is the reference prediction's key as it was before imports existed.
    """
    payload = json.dumps(
        {"q": " ".join(question.split()), **settings, "prediction": prediction}, sort_keys=True
    )
    return hashlib.sha256(payload.encode()).hexdigest()[:16]


def file_stem(report: ResearchReport) -> str:
    stamp = report.created_at.replace(":", "").replace("-", "").replace("+0000", "Z")
    return f"bioresearch_report_{stamp}"
