"""Command-line interface for the Vitiligo Initiative engine.

Run `vitiligo --help` for available commands.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import httpx
import typer
from rich.console import Console
from rich.table import Table
from sqlmodel import col, func, select

from vitiligo import __version__
from vitiligo.config import get_settings
from vitiligo.embed import DEFAULT_MODEL, embed_documents, semantic_search
from vitiligo.evidence import classify_document, evidence_level_label
from vitiligo.graph import (
    export_graph_snapshot,
    get_neighbors,
    search_entities,
    summarize_graph,
)
from vitiligo.graph.seed import seed_graph_from_structured_sources
from vitiligo.ingest import (
    run_crossref_trial_ingestion,
    run_ctgov_ingestion,
    run_drugbank_ingestion,
    run_euctr_ingestion,
    run_fulltext_relation_ingestion,
    run_geo_ingestion,
    run_gwas_ingestion,
    run_ictrp_ingestion,
    run_ictrp_resolution,
    run_ictrp_search_ingestion,
    run_isrctn_ingestion,
    run_jak_class_ingestion,
    run_oa_fulltext_ingestion,
    run_opentargets_ingestion,
    run_pmc_ingestion,
    run_prior_drug_ingestion,
    run_published_trial_ingestion,
    run_pubmed_ingestion,
    run_pubtator_ingestion,
    run_reporter_ingestion,
    run_unannotated_relation_ingestion,
    run_vitiligo_outcome_ingestion,
)
from vitiligo.ingest.pipeline import PRIOR_DRUGS
from vitiligo.ingest.repair import repair_corpus
from vitiligo.logging import configure_logging, get_logger
from vitiligo.priors import list_drug_priors, list_target_priors, summarize_priors
from vitiligo.reports import (
    atlas_to_dict,
    build_candidate_report,
    build_jak_atlas,
    render_candidate_report_markdown,
    render_jak_atlas_markdown,
    report_to_dict,
    write_jak_atlas_csv,
)
from vitiligo.reports.jak_arms import (
    ArmEndpointRow,
    harmonize_arms,
    summarize_arms,
    write_arms_csv,
)
from vitiligo.sources.ctgov import DEFAULT_VITILIGO_QUERY as CTGOV_DEFAULT_QUERY
from vitiligo.sources.drugbank import DEFAULT_VITILIGO_QUERY as DRUGBANK_DEFAULT_QUERY
from vitiligo.sources.euctr import DEFAULT_VITILIGO_QUERY as EUCTR_DEFAULT_QUERY
from vitiligo.sources.geo import DEFAULT_VITILIGO_QUERY as GEO_DEFAULT_QUERY
from vitiligo.sources.opentargets import DEFAULT_DISEASE_QUERY as OPENTARGETS_DEFAULT_QUERY
from vitiligo.sources.opentargets import DEFAULT_TARGET_LIMIT
from vitiligo.sources.pmc import DEFAULT_VITILIGO_QUERY as PMC_DEFAULT_QUERY
from vitiligo.sources.pubmed import DEFAULT_VITILIGO_QUERY as PUBMED_DEFAULT_QUERY
from vitiligo.storage import (
    Document,
    Embedding,
    IngestionRun,
    SourceKind,
    Trial,
    TrialSourceKind,
    init_db,
    session_scope,
)
from vitiligo.trials import TrialFilter, list_trials, summarize_trials
from vitiligo.trials.relevance import JAK_INHIBITORS

app = typer.Typer(
    add_completion=False,
    help="Vitiligo Initiative engine — ingestion, search, and evidence reports.",
    no_args_is_help=True,
)
ingest_app = typer.Typer(
    help="Ingest documents and trials from external sources.", no_args_is_help=True
)
db_app = typer.Typer(help="Inspect the local document store.", no_args_is_help=True)
embed_app = typer.Typer(help="Generate and inspect embeddings.", no_args_is_help=True)
trials_app = typer.Typer(help="Browse the local clinical-trials store.", no_args_is_help=True)
priors_app = typer.Typer(help="Browse drug/target priors from Open Targets.", no_args_is_help=True)
graph_app = typer.Typer(help="Build and query the vitiligo knowledge graph.", no_args_is_help=True)
report_app = typer.Typer(help="Generate reproducible research reports.", no_args_is_help=True)
model_app = typer.Typer(
    help="Scenario models over the JAK arm table (needs: pip install -e '.[model]').",
    no_args_is_help=True,
)
app.add_typer(ingest_app, name="ingest")
app.add_typer(db_app, name="db")
app.add_typer(embed_app, name="embed")
app.add_typer(trials_app, name="trials")
app.add_typer(priors_app, name="priors")
app.add_typer(graph_app, name="graph")
app.add_typer(report_app, name="report")
app.add_typer(model_app, name="model")
discover_app = typer.Typer(
    help="Discovery loop: propose hypotheses, test on held-out evidence, keep a ledger.",
    no_args_is_help=True,
)
app.add_typer(discover_app, name="discover")
papers_app = typer.Typer(
    help="Results tables from open-access papers (curated, cell-verified).", no_args_is_help=True
)
app.add_typer(papers_app, name="papers")
geo_data_app = typer.Typer(
    help="GEO supplementary data files: the matrices themselves, not the metadata.",
    no_args_is_help=True,
)
app.add_typer(geo_data_app, name="geo-data")
mechanism_app = typer.Typer(
    help="Mechanistic hypotheses: claim, evidence, competing explanation, and the test.",
    no_args_is_help=True,
)
app.add_typer(mechanism_app, name="mechanism")
relations_app = typer.Typer(
    help="The relation extractor, trained and judged on BioRED (needs: pip install -e '.[train]').",
    no_args_is_help=True,
)
app.add_typer(relations_app, name="relations")
gnn_app = typer.Typer(
    help="Relational Graph Neural Network for candidate discovery (needs: pip install -e '.[gnn]').",
    no_args_is_help=True,
)
app.add_typer(gnn_app, name="gnn")
cellgemma_app = typer.Typer(
    help="In-silico cellular perturbation benchmark and triage using google/cellgemma-e4b (needs: [train]).",
    no_args_is_help=True,
)
app.add_typer(cellgemma_app, name="cellgemma")
MODEL_HELP = (
    "A model saved by `vitiligo relations train`: its directory, or its Hugging Face id"
    " (id@revision pins one version)."
)
PAPER_CURATION = Path("curation/paper-results.json")
MECHANISM_CURATION = Path("curation/mechanisms.json")

console = Console()
logger = get_logger(__name__)


@app.callback()
def _root(
    log_level: str = typer.Option(
        None,
        "--log-level",
        envvar="LOG_LEVEL",
        help="Override log level (DEBUG | INFO | WARNING | ERROR).",
    ),
) -> None:
    configure_logging(log_level)


@app.command("version")
def version_cmd() -> None:
    """Print the installed version."""
    console.print(f"vitiligo {__version__}")


# --------------------------------------------------------------------- ingest


def _print_ingest_stats(stats_obj: object) -> None:
    table = Table(show_header=False, box=None)
    src = stats_obj.source  # type: ignore[attr-defined]
    table.add_row("Source", src.value if hasattr(src, "value") else str(src))
    table.add_row("Total found", str(stats_obj.total_found))  # type: ignore[attr-defined]
    table.add_row("Fetched", str(stats_obj.fetched))  # type: ignore[attr-defined]
    table.add_row("Inserted", str(stats_obj.inserted))  # type: ignore[attr-defined]
    table.add_row("Updated", str(stats_obj.updated))  # type: ignore[attr-defined]
    skipped = getattr(stats_obj, "skipped", 0)
    if skipped:
        table.add_row("Skipped", str(skipped))
    table.add_row("Run id", str(stats_obj.run_id))  # type: ignore[attr-defined]
    console.print(table)


@ingest_app.command("pubmed")
def ingest_pubmed(
    query: str = typer.Option(
        PUBMED_DEFAULT_QUERY,
        "--query",
        "-q",
        help="PubMed search expression.",
    ),
    batch_size: int = typer.Option(200, "--batch-size", "-b", help="Records per efetch call."),
    limit: int | None = typer.Option(
        None,
        "--limit",
        "-l",
        help="Cap total records (smoke testing).",
    ),
) -> None:
    """Search PubMed and persist all matching records into the local store."""
    settings = get_settings()
    console.rule("[bold]PubMed ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_pubmed_ingestion(query=query, batch_size=batch_size, limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("pmc")
def ingest_pmc(
    query: str = typer.Option(
        PMC_DEFAULT_QUERY,
        "--query",
        "-q",
        help="PMC search expression (Open Access subset by default).",
    ),
    batch_size: int = typer.Option(50, "--batch-size", "-b", help="Records per efetch call."),
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap total records."),
) -> None:
    """Search PMC Open Access and persist full-text records into the local store."""
    settings = get_settings()
    console.rule("[bold]PMC OA ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_pmc_ingestion(query=query, batch_size=batch_size, limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("oa-fulltext")
def ingest_oa_fulltext(
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap papers attempted."),
    pmid: list[str] | None = typer.Option(  # noqa: B008 (a repeated option is a list)
        None, "--pmid", help="Only these PubMed ids."
    ),
    refresh: bool = typer.Option(False, "--refresh", help="Refetch even when a body is held."),
) -> None:
    """Fetch the open-access body of papers held only as abstracts.

    Only a Creative Commons copy is taken, and the licence is stored beside
    the text. Most publishers refuse a programmatic request even for an
    article they licensed CC BY, so a low success rate here is the
    publishers' answer, not a failure of the fetch.
    """
    settings = get_settings()
    console.rule("[bold]Open-access full text[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    if not settings.unpaywall_email:
        console.print(
            "[yellow]UNPAYWALL_EMAIL is not set.[/yellow] Unpaywall requires a contact "
            "address on every call, so nothing will be looked up."
        )
    console.print()

    stats = run_oa_fulltext_ingestion(source_ids=pmid or None, limit=limit, refresh=refresh)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("published-trials")
def ingest_published_trials() -> None:
    """Build trial records for vitiligo trials that were never registered.

    PubMed lists 522 published vitiligo trials and 28 carry a registry
    accession. The rest were run, reported and never registered, mostly
    because they predate the 2005 rule, and a trials table built from
    registries cannot see them. Marked ``scope: published_only``: vitiligo
    trials, but not registered ones.
    """
    settings = get_settings()
    console.rule("[bold]Trials that exist only as papers[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print("[dim]A paper is not a protocol: title, abstract, country and year only.[/dim]")
    console.print()

    stats = run_published_trial_ingestion()

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("crossref-trials")
def ingest_crossref_trials() -> None:
    """Hold the trials reported in journals MEDLINE does not index.

    Every other source here reads PubMed, so the corpus knew only the trials
    published in the 5,500 journals MEDLINE indexes. Crossref registers a DOI
    for the rest: Pakistani, Egyptian, Indian, Chinese and Unani dermatology
    journals, and the conference abstracts of the BJD, JAAD and JID. Marked
    ``scope: published_only``, like any other trial known only from its paper.
    """
    settings = get_settings()
    console.rule("[bold]Trials from journals outside MEDLINE[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print("[dim]Crossref has no publication types, so the title is the evidence.[/dim]")
    console.print()

    stats = run_crossref_trial_ingestion()

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("pubtator")
def ingest_pubtator() -> None:
    """Read the relations the literature asserts into the knowledge graph.

    PubTator 3.0 has already read every PubMed abstract in the corpus for
    chemicals, diseases, genes and the relations between them. Each relation
    is checked against MeSH before it becomes an edge -- the disease against
    the words the paper used, the chemical against whether anyone gives it --
    and every edge is marked ``asserted``.
    """
    settings = get_settings()
    console.rule("[bold]Relations the literature asserts[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(
        "[dim]Read by PubTator 3.0, checked against MeSH, written as asserted edges.[/dim]"
    )
    console.print()

    stats = run_pubtator_ingestion()

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("fulltext-relations")
def ingest_fulltext_relations(
    model: str = typer.Option(..., help=MODEL_HELP),
) -> None:
    """Read the relations in the bodies of the full texts into the knowledge graph.

    PubTator reads relations only out of abstracts. This reads every other
    passage of the full texts it annotated, with a model trained and judged on
    BioRED, and loads what it finds through the same checks as PubTator's.
    """
    console.rule("[bold]Relations in the full texts[/bold]")
    console.print(f"Database: [cyan]{get_settings().resolved_db_path}[/cyan]")
    console.print(f"Model: [cyan]{model}[/cyan]")
    console.print()

    stats = run_fulltext_relation_ingestion(Path(model))

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("unannotated-relations")
def ingest_unannotated_relations(
    model: str = typer.Option(..., help=MODEL_HELP),
) -> None:
    """Read relations out of the text PubTator never annotated into the graph.

    The Crossref papers, the NIH project abstracts and the registered trials'
    summaries: entities found by a lexicon of PubTator's own forms, relations
    read by the trained model, both checked as PubTator's are.
    """
    console.rule("[bold]Relations in text PubTator never read[/bold]")
    console.print(f"Database: [cyan]{get_settings().resolved_db_path}[/cyan]")
    console.print(f"Model: [cyan]{model}[/cyan]")
    console.print()

    stats = run_unannotated_relation_ingestion(Path(model))

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("prior-relations")
def ingest_prior_relations(
    model: str = typer.Option(..., help=MODEL_HELP),
    dry_run: bool = typer.Option(
        False, "--dry-run", help="List the relations that would load; write nothing."
    ),
) -> None:
    """Read the relations of drug priors PubTator never tags into the graph.

    Afamelanotide, povorcitinib, etanercept and three more: their names mark them
    in the documents that write them, and the trained model reads the passages.
    """
    from vitiligo.ingest.pipeline import run_prior_relation_ingestion

    console.rule("[bold]Relations of drug priors PubTator never tags[/bold]")
    stats, loaded = run_prior_relation_ingestion(Path(model), dry_run=dry_run)
    for row in loaded:
        console.print(
            f"{row['subject']} -[{row['predicate']}]-> {row['object']} "
            f"({row['source_id']}, {row['score']}): {str(row['snippet'] or '')[:240]}",
            markup=False,
            highlight=False,
        )
    console.print()
    console.rule("[bold green]Done[/bold green]" + (" (dry run)" if dry_run else ""))
    _print_ingest_stats(stats)


@relations_app.command("train")
def relations_train(
    encoder: str = typer.Option(
        ..., help="A Hugging Face encoder, e.g. microsoft/deberta-v3-base."
    ),
    out: str = typer.Option(..., help="The directory to save the model in."),
    epochs: int = typer.Option(15, help="Passes over the training documents."),
    lr: float = typer.Option(2e-5, help="Learning rate for the encoder."),
    silver: bool = typer.Option(
        False, help="Train on PubTator's reading of this corpus instead of BioRED's training split."
    ),
    init: str | None = typer.Option(None, help="Start from a saved model's weights."),
) -> None:
    """Train the relation model; BioRED's development split picks the epoch."""
    from vitiligo.relations.train import train_model

    best = train_model(
        encoder,
        Path(out),
        epochs=epochs,
        encoder_lr=lr,
        silver=silver,
        init=Path(init) if init else None,
    )
    console.print(
        f"Best epoch {best['epoch']}: dev precision {best['precision']:.3f}, "
        f"recall {best['recall']:.3f}, F1 [bold]{best['f1']:.3f}[/bold]. Saved to {out}"
    )


@relations_app.command("evaluate")
def relations_evaluate(
    model: str = typer.Option(..., help=MODEL_HELP),
    split: str = typer.Option(
        "Test", help="Train, Dev or Test of BioRED, or PubTator for the held-out abstracts here."
    ),
) -> None:
    """Score a saved model on a BioRED split: pair and type, then pair alone."""
    from vitiligo.relations.train import evaluate_model

    title = (
        "Agreement with PubTator, held-out abstracts" if split == "PubTator" else f"BioRED {split}"
    )
    table = Table(title=title)
    for column in ("Match", "Precision", "Recall", "F1", "Correct", "Predicted", "Gold"):
        table.add_column(column, justify="right" if column != "Match" else "left")
    for name, result in evaluate_model(Path(model), split).items():
        table.add_row(
            "pair and type" if name == "relation" else "pair",
            f"{result.precision:.3f}",
            f"{result.recall:.3f}",
            f"{result.f1:.3f}",
            str(result.correct),
            str(result.predicted),
            str(result.gold),
        )
    console.print(table)


@gnn_app.command("export")
def gnn_export(
    force_reload: bool = typer.Option(False, "--force", help="Force rebuild from SQLite database."),
    triples_tsv: Path | None = typer.Option(  # noqa: B008
        None, "--tsv", help="Optional path to export TSV triples for PyKEEN."
    ),
) -> None:
    """Build and cache the GNN tensor dataset from SQLite."""
    from vitiligo.gnn.dataset import load_graph_dataset

    console.rule("[bold]GNN Dataset Construction[/bold]")
    dataset = load_graph_dataset(force_reload=force_reload)
    console.print(f"Entities: [bold green]{dataset.num_nodes:,}[/bold green]")
    console.print(f"Edges: [bold green]{dataset.num_edges:,}[/bold green]")
    console.print(f"Relations: [bold green]{dataset.num_relations}[/bold green]")

    table = Table(title="Node Breakdown by Kind")
    table.add_column("Kind", style="cyan")
    table.add_column("Count", justify="right")
    for kind, indices in sorted(
        dataset.kind_to_indices.items(), key=lambda x: len(x[1]), reverse=True
    ):
        table.add_row(kind, f"{len(indices):,}")
    console.print(table)

    if triples_tsv is not None:
        dataset.export_triples_tsv(triples_tsv)
        console.print(f"Exported triples TSV to [cyan]{triples_tsv}[/cyan]")


@gnn_app.command("baseline")
def gnn_baseline(
    model: str = typer.Option("ComplEx", "--model", help="ComplEx, RotatE, or TransE."),
    epochs: int = typer.Option(20, "--epochs", help="Training epochs."),
    dim: int = typer.Option(64, "--dim", help="Embedding dimension."),
    batch_size: int = typer.Option(512, "--batch-size", help="Batch size."),
) -> None:
    """Run a standard PyKEEN Knowledge Graph Embedding baseline benchmark."""
    from vitiligo.gnn.baseline import run_kge_baseline

    console.rule(f"[bold]KGE Baseline: {model}[/bold]")
    metrics = run_kge_baseline(
        model_name=model, num_epochs=epochs, embedding_dim=dim, batch_size=batch_size
    )

    table = Table(title=f"Baseline Results ({model})")
    table.add_column("Metric", style="cyan")
    table.add_column("Value", justify="right", style="bold")
    table.add_row("MRR", f"{metrics.mean_reciprocal_rank:.4f}")
    table.add_row("Hits@10", f"{metrics.hits_at_10:.4f}")
    table.add_row("Hits@5", f"{metrics.hits_at_5:.4f}")
    table.add_row("Hits@1", f"{metrics.hits_at_1:.4f}")
    table.add_row("Mean Rank", f"{metrics.mean_rank:.1f}")
    console.print(table)


@gnn_app.command("build-dataset")
def gnn_build_dataset(
    out_dir: str = typer.Option(
        ..., "--out-dir", help="Folder for the new dataset and its caches; the published ones stay."
    ),
    refresh_smiles: bool = typer.Option(
        False, "--refresh-smiles", help="Ask PubChem again for drugs it did not resolve before."
    ),
) -> None:
    """Build a training dataset from the current database: graph and 1,936-D node features.

    The graph comes from the database's edges, weighted on the causal ladder;
    each entity gets a BiomedBERT name embedding (768), a Morgan fingerprint
    (1,024), HGNC gene groups (128) and the GEO profile (16). This is how
    data/cache/gnn/vitiligo_gnn_dataset_enriched.pt, the published model's
    training data, was built from the database of 9 November 2026; to train on a
    new build, copy its vitiligo_gnn_dataset_enriched.pt there.
    """
    import shutil
    from pathlib import Path

    from vitiligo.gnn.chemicals import DEFAULT_SMILES_CACHE
    from vitiligo.gnn.dataset import load_graph_dataset
    from vitiligo.gnn.geo_meta import (
        FEATURE_BLOCKS,
        GEO_DIMENSIONS,
        build_enriched_graph_dataset,
        empty_dimensions,
    )

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    init_db()
    base = load_graph_dataset(cache_path=out / "vitiligo_gnn_dataset.pt", force_reload=True)
    smiles = out / "drug_smiles.json"
    if DEFAULT_SMILES_CACHE.exists() and not smiles.exists():
        shutil.copyfile(DEFAULT_SMILES_CACHE, smiles)
    dataset = build_enriched_graph_dataset(
        base,
        output_path=out / "vitiligo_gnn_dataset_enriched.pt",
        geo_cache_path=out / "geo_consensus_16d.pt",
        chemical_cache_path=out / "chemical_fingerprints.pt",
        smiles_cache_path=smiles,
        refresh_unresolved=refresh_smiles,
    )
    console.print(
        f"{dataset.num_nodes:,} entities, {dataset.num_edges:,} edges across "
        f"{dataset.num_relations} relations -> {out / 'vitiligo_gnn_dataset_enriched.pt'}"
    )
    assert dataset.node_features is not None
    for dim in empty_dimensions(dataset.node_features[:, FEATURE_BLOCKS[-1][1] :]):
        console.print(f"[yellow]GEO dimension {dim} ({GEO_DIMENSIONS[dim]}) is empty[/yellow]")


@gnn_app.command("check-features")
def gnn_check_features(
    dataset_path: str = typer.Option(
        "data/cache/gnn/vitiligo_gnn_dataset_enriched.pt",
        "--dataset",
        help="The dataset whose node features to rebuild and compare.",
    ),
) -> None:
    """Rebuild a dataset's 1,936-D node features from the raw inputs and compare them.

    Each block is recomputed into a temporary folder: BiomedBERT name embeddings
    (data/models/relations/biomedbert-silver-gold), Morgan fingerprints from the
    recorded SMILES, HGNC gene groups and the GEO profile from the series under
    data/geo. Nothing is fetched but GSE344141's mouse gene symbols, once, when
    their cache is missing, and no cache is overwritten. Exits 1 if a block
    differs.
    """
    import tempfile
    from pathlib import Path

    from vitiligo.gnn.dataset import load_graph_dataset
    from vitiligo.gnn.geo_meta import (
        FEATURE_BLOCKS,
        GEO_DIMENSIONS,
        check_node_features,
        empty_dimensions,
    )

    path = Path(dataset_path)
    if not path.is_file():
        console.print(f"[red]No dataset at {path}[/red]")
        raise typer.Exit(1)
    dataset = load_graph_dataset(cache_path=path)
    with tempfile.TemporaryDirectory() as tmp:
        rows = check_node_features(dataset, Path(tmp))
    table = Table(title=f"Node features of {path.name}, rebuilt from the raw inputs")
    for column in ("Block", "Columns", "Identical", "Largest difference"):
        table.add_column(column)
    for r in rows:
        table.add_row(
            str(r["block"]),
            str(r["columns"]),
            "yes" if r["identical"] else "[red]no[/red]",
            f"{r['max_difference']:.3g}",
        )
    console.print(table)
    assert dataset.node_features is not None
    for dim in empty_dimensions(dataset.node_features[:, FEATURE_BLOCKS[-1][1] :]):
        console.print(f"[yellow]GEO dimension {dim} ({GEO_DIMENSIONS[dim]}) is empty[/yellow]")
    if not all(r["identical"] for r in rows):
        raise typer.Exit(1)


@gnn_app.command("train")
def gnn_train(
    epochs: int = typer.Option(25, "--epochs", help="Number of training epochs."),
    lr: float = typer.Option(0.005, "--lr", help="Learning rate."),
    dim: int = typer.Option(128, "--dim", help="Hidden dimension."),
    layers: int = typer.Option(2, "--layers", help="Number of Relational GNN layers."),
    batch_size: int = typer.Option(4096, "--batch-size", help="Batch size."),
    encoder: str = typer.Option("rgat", "--encoder", help="Encoder type: 'rgat' or 'rgcn'."),
    heads: int = typer.Option(4, "--heads", help="Number of attention heads (for RGAT)."),
    decoder: str = typer.Option(
        "complex", "--decoder", help="Link decoder: 'complex' or 'distmult'."
    ),
    neg_samples: int = typer.Option(4, "--neg-samples", help="Negative candidates per edge."),
) -> None:
    """Train the Relational GNN on knowledge graph edge prediction."""
    from vitiligo.gnn.train import train_relational_gnn

    console.rule(f"[bold]Relational GNN Training ({encoder.upper()} + {decoder.upper()})[/bold]")
    _model, report = train_relational_gnn(
        num_epochs=epochs,
        lr=lr,
        hidden_dim=dim,
        num_layers=layers,
        batch_size=batch_size,
        encoder_type=encoder,
        heads=heads,
        decoder_type=decoder,
        num_neg_samples=neg_samples,
    )
    test_metrics = report["test_metrics"]
    console.print(f"Training completed in [bold]{report['training_time_seconds']}s[/bold]")
    console.print(
        f"Best Val Filtered MRR:    [bold green]{report['best_val_mrr']:.4f}[/bold green]"
    )
    console.print(
        f"Test Filtered MRR:        [bold green]{test_metrics.get('filtered_mrr', test_metrics['mrr']):.4f}[/bold green]"
    )
    console.print(
        f"Test Filtered Hits@10:    [bold green]{test_metrics.get('filtered_hits_at_10', test_metrics['hits_at_10']) * 100:.2f}%[/bold green]"
    )
    console.print(
        f"Therapeutic Subset MRR:   [bold cyan]{test_metrics.get('therapeutic_mrr', test_metrics['mrr']):.4f}[/bold cyan]"
    )
    console.print(
        f"Therapeutic Hits@10:      [bold cyan]{test_metrics.get('therapeutic_hits_at_10', test_metrics['hits_at_10']) * 100:.2f}%[/bold cyan]"
    )
    console.print(f"Raw Test MRR:             [bold yellow]{test_metrics['mrr']:.4f}[/bold yellow]")

    # Per-relation breakdown table
    per_rel = test_metrics.get("per_relation", {})
    if per_rel:
        table = Table(title="Test Set Performance by Relation Type")
        table.add_column("Relation", style="bold")
        table.add_column("Edges", justify="right")
        table.add_column("Filt MRR", justify="right", style="green")
        table.add_column("Filt Hits@1", justify="right")
        table.add_column("Filt Hits@10", justify="right", style="cyan")
        table.add_column("Filt Med Rank", justify="right")
        table.add_column("Raw MRR", justify="right", style="yellow")

        for r_name, m in sorted(per_rel.items(), key=lambda x: -x[1]["count"]):
            table.add_row(
                r_name,
                str(m["count"]),
                f"{m['filtered_mrr']:.4f}",
                f"{m.get('filtered_hits_at_1', 0.0) * 100:.1f}%",
                f"{m['filtered_hits_at_10'] * 100:.1f}%",
                f"{m.get('filtered_median_rank', 0.0):.0f}",
                f"{m['raw_mrr']:.4f}",
            )
        console.print(table)


@gnn_app.command("screen")
def gnn_screen(
    top_k: int = typer.Option(
        15, "--top-k", help="Number of top candidates per category to display."
    ),
) -> None:
    """Run candidate screening across durability, stem-cell regeneration, and combinations."""
    from vitiligo.gnn.screen import screen_candidates

    console.rule("[bold]Curative Triad Discovery Screen[/bold]")
    results = screen_candidates(top_k=top_k)

    # Durability table
    table_dur = Table(title="Top Durability Candidates (T_RM Disarmament)")
    table_dur.add_column("Rank", justify="right", style="cyan")
    table_dur.add_column("Drug", style="bold")
    table_dur.add_column("Score", justify="right")
    table_dur.add_column("Safety Profile", style="dim")
    table_dur.add_column("Matched Targets")
    for r in results["durability_top_k"][:10]:
        targets = ", ".join(r["target_matches"]) if r["target_matches"] else "Pathway modulation"
        safety = r.get("safety_tier", "Standard")
        table_dur.add_row(
            str(r["rank"]),
            r["drug_name"],
            f"{r['affinity_score']:.3f}",
            safety,
            targets,
        )
    console.print(table_dur)

    # Regeneration table
    table_reg = Table(title="Top Regeneration Candidates (Stem Cell Awakening & PDE4B Reversal)")
    table_reg.add_column("Rank", justify="right", style="cyan")
    table_reg.add_column("Drug", style="bold")
    table_reg.add_column("Score", justify="right")
    table_reg.add_column("Safety Profile", style="dim")
    table_reg.add_column("Matched Targets")
    for r in results["regeneration_top_k"][:10]:
        targets = ", ".join(r["target_matches"]) if r["target_matches"] else "Pathway modulation"
        safety = r.get("safety_tier", "Standard")
        table_reg.add_row(
            str(r["rank"]),
            r["drug_name"],
            f"{r['affinity_score']:.3f}",
            safety,
            targets,
        )
    console.print(table_reg)

    # Combination table
    table_comb = Table(title="Top Synergistic 2-Drug Cocktails")
    table_comb.add_column("Rank", justify="right", style="cyan")
    table_comb.add_column("Immune Reset", style="bold green")
    table_comb.add_column("Regenerative Adjuvant", style="bold magenta")
    table_comb.add_column("Score", justify="right")
    table_comb.add_column("Target Coverage")
    for c in results["synergistic_combinations_top_k"][:8]:
        imm_t = ", ".join(c["immune_targets"])
        reg_t = ", ".join(c["regenerative_targets"])
        table_comb.add_row(
            str(c["rank"]),
            c["immune_drug"],
            c["regenerative_drug"],
            f"{c['combined_score']:.3f}",
            f"{imm_t} + {reg_t}",
        )
    console.print(table_comb)
    console.print(
        "Saved detailed reports to [cyan]exports/gnn_candidate_report.json[/cyan] and [cyan]exports/gnn-discovery-report.md[/cyan]"
    )


@gnn_app.command("rerank")
def gnn_rerank(
    top_stage1: int = typer.Option(
        60, "--top-stage1", help="Number of Stage-1 candidates to retrieve."
    ),
    top_final: int = typer.Option(
        20, "--top-final", help="Number of final Stage-2 candidates to report."
    ),
) -> None:
    """Run two-stage candidate retrieval and dense cross-encoder reranking."""
    from vitiligo.gnn.rerank import rerank_curative_candidates

    console.rule("[bold]Stage-2 Dense Cross-Encoder Reranker[/bold]")
    results = rerank_curative_candidates(top_stage1=top_stage1, top_final=top_final)

    table = Table(title="Stage-2 Reranked Curative Candidates")
    table.add_column("Rank", justify="right", style="cyan")
    table.add_column("Drug", style="bold")
    table.add_column("Rerank Score", justify="right")
    table.add_column("Confidence", justify="right")
    table.add_column("GNN S1", justify="right", style="dim")
    table.add_column("Safety Tier", style="dim")
    table.add_column("Curative Triad Alignment")
    for c in results["top_candidates"]:
        table.add_row(
            str(c.stage2_rank),
            c.drug_name,
            f"{c.reranker_score:.3f}",
            f"{c.probability:.1%}",
            f"{c.gnn_affinity_score:.3f}",
            c.safety_tier,
            c.curative_triad_alignment,
        )
    console.print(table)
    console.print(
        f"Saved reranked reports to [cyan]{results['export_json']}[/cyan] and [cyan]{results['export_markdown']}[/cyan]"
    )


@gnn_app.command("predict")
def gnn_predict(
    head: str | None = typer.Argument(
        None, help="Head entity name (e.g. 'baricitinib' or drug name)."
    ),
    relation: str | None = typer.Argument(
        None, help="Relation predicate (e.g. 'TREATS', 'INHIBITS', 'ACTIVATES')."
    ),
    tail: str | None = typer.Option(
        None,
        "--tail",
        "-t",
        help="Tail entity name for reverse or triple query (e.g. 'PDE4B', 'MITF', 'vitiligo').",
    ),
    rel_opt: str | None = typer.Option(
        None, "--relation", "-r", help="Relation predicate override."
    ),
    top_k: int = typer.Option(10, "--top-k", help="Number of predictions."),
    kind: str | None = typer.Option(
        None, "--kind", help="Filter target entity kind (e.g. DRUG, TARGET, DISEASE)."
    ),
    canonical: bool = typer.Option(
        True, "--canonical/--all", help="Restrict DRUG predictions to canonical molecules."
    ),
) -> None:
    """Predict top candidate entities or score a link across forward, reverse, or triple queries:
    1. Forward: vitiligo gnn predict baricitinib INHIBITS --kind TARGET
    2. Reverse: vitiligo gnn predict --tail PDE4B -r INHIBITS --kind DRUG
    3. Triple: vitiligo gnn predict baricitinib TREATS --tail vitiligo
    """
    rel = rel_opt or relation or "TREATS"
    if not head and not tail:
        console.print("[red]Error: Either head or --tail must be provided.[/red]")
        raise typer.Exit(code=1)

    from vitiligo.gnn.dataset import load_graph_dataset
    from vitiligo.gnn.train import load_trained_gnn

    dataset = load_graph_dataset()
    model = load_trained_gnn()
    results = model.predict_top_k(
        head_name=head,
        tail_name=tail,
        rel_name=rel,
        dataset=dataset,
        top_k=top_k,
        target_kind=kind,
        canonical_only=canonical,
    )

    if head and tail:
        title = f"Triple Link Score: ({head}, {rel}, {tail})"
        table = Table(title=title)
        table.add_column("Head", style="bold")
        table.add_column("Relation", style="cyan")
        table.add_column("Tail", style="bold")
        table.add_column("Score", justify="right")
        for r in results:
            table.add_row(
                str(r.get("head", head)),
                str(r.get("relation", rel)),
                str(r.get("tail", tail)),
                f"{r['score']:.3f}",
            )
        console.print(table)
        return

    query_str = f"({head}, {rel}, ?)" if head else f"(?, {rel}, {tail})"
    table = Table(title=f"Predictions: {query_str}")
    table.add_column("Rank", justify="right", style="cyan")
    table.add_column("Entity", style="bold")
    table.add_column("Kind", style="dim")
    table.add_column("Score", justify="right")
    for r in results:
        table.add_row(
            str(r["rank"]),
            str(r["name"]),
            str(r["kind"]),
            f"{r['score']:.3f}",
        )
    console.print(table)


@gnn_app.command("synergy")
def gnn_synergy(
    top_candidates: int = typer.Option(
        30, "--candidates", help="Number of top single agents to evaluate."
    ),
    top_k: int = typer.Option(20, "--top-k", help="Number of synergistic pairs to display."),
    out_json: str = typer.Option(
        "exports/gnn_pairwise_synergy_matrix.json", "--out-json", help="Path to JSON output."
    ),
    out_md: str = typer.Option(
        "exports/pairwise-synergy-matrix.md", "--out-md", help="Path to Markdown report."
    ),
) -> None:
    """Screen pairwise in-silico combination hypotheses by pathway complementarity and target orthogonality."""
    from pathlib import Path

    from vitiligo.gnn.synergy import screen_pairwise_synergy

    results = screen_pairwise_synergy(
        top_n_candidates=top_candidates,
        top_k_pairs=top_k,
        out_json=Path(out_json),
        out_md=Path(out_md),
    )

    table = Table(title="Top In-Silico Combination Hypotheses (3-Pillar Framework)")
    table.add_column("Rank", justify="right", style="cyan")
    table.add_column("Combination", style="bold")
    table.add_column("Pair Score", justify="right")
    table.add_column("Complementarity", justify="right")
    table.add_column("Orthogonality", justify="right")
    table.add_column("Mechanistic Rationale")

    for r in results[:top_k]:
        table.add_row(
            str(r.rank),
            f"{r.drug_a.capitalize()} + {r.drug_b.capitalize()}",
            f"{r.synergy_score:.2f}",
            f"{r.pathway_complementarity:.2f}",
            f"{r.target_orthogonality:.2f}",
            r.mechanistic_rationale,
        )
    console.print(table)
    console.print(f"Detailed report written to [cyan]{out_md}[/cyan]")


@gnn_app.command("reverse-screen")
def gnn_reverse_screen(
    top_k: int = typer.Option(10, "--top-k", help="Top candidates per bottleneck target."),
    filter_cytotoxic: bool = typer.Option(
        True, "--filter-cytotoxic/--all", help="Exclude cytotoxic chemotherapy agents."
    ),
    out_json: str = typer.Option(
        "exports/reverse_target_screening.json", "--out-json", help="Path to JSON output."
    ),
    out_md: str = typer.Option(
        "exports/reverse-target-screening.md", "--out-md", help="Path to Markdown report."
    ),
) -> None:
    """Reverse target screening across the Curative Triad (? -> Target)."""
    from pathlib import Path

    from vitiligo.gnn.reverse_screen import run_reverse_target_screening

    results = run_reverse_target_screening(
        top_per_target=top_k,
        filter_cytotoxic=filter_cytotoxic,
        out_json=Path(out_json),
        out_md=Path(out_md),
    )

    for _key, res in results.items():
        table = Table(title=f"{res.pillar}: ({res.relation} {res.target_name})")
        table.add_column("Rank", justify="right", style="cyan")
        table.add_column("Candidate Drug", style="bold")
        table.add_column("ComplEx score", justify="right")
        table.add_column("Mechanism Class", style="dim")
        table.add_column("Safety tier")
        for h in res.hits:
            table.add_row(
                str(h.rank),
                h.drug_name,
                f"{h.score:.3f}",
                h.mechanism_class,
                h.safety_tier,
            )
        console.print(table)
        console.print()

    console.print(f"Detailed discovery report written to [cyan]{out_md}[/cyan]")


@cellgemma_app.command("baselines")
def cellgemma_baselines(
    force_rebuild: bool = typer.Option(
        False, "--force", help="Rebuild vitiligo GEO pseudobulk baselines from raw archives."
    ),
) -> None:
    """Build or inspect vitiligo GEO baseline profiles for CellGemma."""
    from vitiligo.cellgemma.baselines import load_all_vitiligo_baselines

    profiles = load_all_vitiligo_baselines(force_rebuild=force_rebuild)
    table = Table(title="Vitiligo Baseline Transcriptomic States for CellGemma")
    table.add_column("Baseline ID", style="cyan")
    table.add_column("Source", style="bold")
    table.add_column("Cells / Samples", justify="right")
    table.add_column("Donors", justify="right")
    table.add_column("Expressed Genes", justify="right")
    for p in profiles.values():
        table.add_row(
            p.baseline_id,
            p.source_gse,
            f"{p.n_cells_or_samples:,}",
            str(p.n_donors),
            f"{len(p.raw_counts):,}",
        )
    console.print(table)


@cellgemma_app.command("sanity")
def cellgemma_sanity(
    max_new_tokens: int = typer.Option(1024, "--max-new-tokens", help="Stage-1 token cap."),
    seed: int = typer.Option(42, "--seed", help="Deterministic PRNG seed."),
    force: bool = typer.Option(False, "--force", help="Bypass prediction cache."),
) -> None:
    """Run the official Tahoe Panobinostat (0.5 uM) sanity check on google/cellgemma-e4b."""
    from vitiligo.cellgemma.engine import CellGemmaRunner

    runner = CellGemmaRunner()
    res = runner.predict_official_control(
        max_new_tokens=max_new_tokens,
        seed=seed,
        force_rerun=force,
    )
    console.print(
        f"[bold green]Panobinostat (tahoe cell 0)[/bold green] on [cyan]{res.device} ({res.dtype})[/cyan]: "
        f"{len(res.up_genes)} up, {len(res.down_genes)} down, {res.output_tokens} tok in {res.elapsed_s:.1f}s "
        f"(truncated={res.is_truncated})"
    )
    console.print(f"Top up:   {', '.join(res.up_genes[:12])}")
    console.print(f"Top down: {', '.join(res.down_genes[:12])}")


@cellgemma_app.command("gate1")
def cellgemma_gate1(
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(4, "--batch-size", help="Batched prompts per forward pass."),
    seed: int = typer.Option(42, "--seed", help="Deterministic PRNG seed."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_gate1_benchmark.json", "--out-json", help="JSON benchmark output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-gate1-report.md", "--out-md", help="Markdown benchmark report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run the pre-registered Gate 1 CellGemma benchmark (PREREG-CELLGEMMA-GATE1-2026-V1)."""
    from vitiligo.cellgemma.benchmark import run_gate1_benchmark

    console.rule("[bold]CellGemma Gate 1 Benchmark (PREREG-CELLGEMMA-GATE1-2026-V1)[/bold]")
    payload = run_gate1_benchmark(
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        seed=seed,
        temperature=temperature,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
    )
    dec = payload["decision"]
    console.print(f"\n[bold]Gate 1 Verdict:[/bold] [cyan]{dec['verdict']}[/cyan]")
    console.print(dec["recommendation"])
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@cellgemma_app.command("screen")
def cellgemma_screen(
    concentration_um: float = typer.Option(
        1.0, "--conc", help="Small-molecule concentration (uM)."
    ),
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(4, "--batch-size", help="Batched prompts per forward pass."),
    seed: int = typer.Option(42, "--seed", help="Deterministic PRNG seed."),
    out_json: str = typer.Option(
        "exports/cellgemma_perturbation_screen.json", "--out-json", help="JSON screen output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-screen-report.md", "--out-md", help="Markdown screen report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
    allow_failed_gate1: bool = typer.Option(
        False,
        "--allow-failed-gate1",
        help="Override pre-registered Gate 1 stop rule for exploratory diagnostics only.",
    ),
) -> None:
    """Run offline CellGemma perturbation triage across Stage-2 reranked candidates."""
    from vitiligo.cellgemma.benchmark import run_candidate_screen

    console.rule("[bold]CellGemma In-Silico Perturbation Triage Screen[/bold]")
    payload = run_candidate_screen(
        concentration_um=concentration_um,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        seed=seed,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
        allow_failed_gate1=allow_failed_gate1,
    )
    console.print(
        f"Screened [bold green]{payload['n_screened']}[/bold green] candidates -> "
        f"[cyan]{out_json}[/cyan] & [cyan]{out_md}[/cyan]"
    )


@cellgemma_app.command("immune-gate")
def cellgemma_immune_gate(
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(2, "--batch-size", help="Batched prompts per forward pass."),
    seed: int = typer.Option(42, "--seed", help="Deterministic PRNG seed."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_immune_benchmark.json", "--out-json", help="JSON benchmark output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-immune-report.md", "--out-md", help="Markdown benchmark report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run Gate 2 in-distribution immune benchmark (parse cytokines + jurkat CRISPRi)."""
    from vitiligo.cellgemma.immune_benchmark import run_immune_gate_benchmark

    console.rule("[bold]CellGemma Gate 2 Immune Benchmark (PREREG-CELLGEMMA-IMMUNE-2026-V2)[/bold]")
    payload = run_immune_gate_benchmark(
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        seed=seed,
        temperature=temperature,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
    )
    dec = payload["decision"]
    console.print(f"\n[bold]Immune Gate Verdict:[/bold] [cyan]{dec['verdict']}[/cyan]")
    console.print(dec["recommendation"])
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@cellgemma_app.command("cure-screen")
def cellgemma_cure_screen(
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(2, "--batch-size", help="Batched prompts per forward pass."),
    seed: int = typer.Option(42, "--seed", help="Deterministic PRNG seed."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_cure_pathway_screen.json", "--out-json", help="JSON output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-cure-pathway-report.md", "--out-md", help="Markdown report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run validated parse-decoder cytokine escape-driver and IFNG+IL15 combinatorial rescue screen."""
    from vitiligo.cellgemma.cure_screen import run_cure_pathway_screen

    console.rule("[bold]Vitiligo Cytokine Escape & Combinatorial Rescue Screen (V3)[/bold]")
    payload = run_cure_pathway_screen(
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        seed=seed,
        temperature=temperature,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
    )
    s = payload["summary"]
    console.print(
        f"High-potency escape drivers: [bold yellow]{', '.join(s['high_potency_escape_drivers']) or 'none'}[/bold yellow]"
    )
    console.print(
        f"Rescuers meeting bar:       [bold green]{', '.join(s['rescuers_meeting_bar']) or 'none'}[/bold green]"
    )
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@cellgemma_app.command("robustness-screen")
def cellgemma_robustness_screen(
    seeds: str = typer.Option(
        "42,101,202,303,404",
        "--seeds",
        help="Comma-separated PRNG seeds for independent Monte Carlo draws.",
    ),
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(2, "--batch-size", help="Batched prompts per forward pass."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_robustness_validation.json", "--out-json", help="JSON output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-robustness-report.md", "--out-md", help="Markdown report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run PREREG-CELLGEMMA-ROBUSTNESS-2026-V4 multi-seed robustness, triple-storm & synergy audit."""
    from vitiligo.cellgemma.robustness import run_robustness_validation

    seed_tuple = tuple(int(s.strip()) for s in seeds.split(",") if s.strip())
    console.rule("[bold]CellGemma Multi-Seed Robustness & Triple-Storm Validation (V4)[/bold]")
    payload = run_robustness_validation(
        seeds=seed_tuple,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        temperature=temperature,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
    )
    hyp = payload["hypotheses"]
    h1 = hyp["h1_single_rescuer_replication"]
    console.print(
        f"H1 IL1RN: [bold]{h1['IFNG+IL15+IL1RN']['verdict']}[/bold] "
        f"(p={h1['IFNG+IL15+IL1RN']['welch_p_ifn']:.4g}) | "
        f"IL22: [bold]{h1['IFNG+IL15+IL22']['verdict']}[/bold] | "
        f"IL4: [bold]{h1['IFNG+IL15+IL4']['verdict']}[/bold]"
    )
    console.print(
        f"H2 Triple-Storm Rescue: [bold]{hyp['h2_triple_storm_il1b_rescue']['verdict']}[/bold] | "
        f"H3 Dual Synergy: [bold]{hyp['h3_dual_rescue_synergy']['verdict']}[/bold] | "
        f"H4 Specificity: [bold]{hyp['h4_specificity_control']['verdict']}[/bold]"
    )
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@cellgemma_app.command("multidecoder-gate")
def cellgemma_multidecoder_gate(
    seeds: str = typer.Option(
        "42,101,202,303,404",
        "--seeds",
        help="Comma-separated PRNG seeds for Track 3B dong combinatorial audit.",
    ),
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(2, "--batch-size", help="Batched prompts per forward pass."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_multidecoder_benchmark.json", "--out-json", help="JSON output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-multidecoder-report.md", "--out-md", help="Markdown report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run PREREG-CELLGEMMA-MULTIDECODER-2026-V5 (4 small-mol decoders, dong 5-seed, tisch mirror)."""
    from vitiligo.cellgemma.multidecoder import run_multidecoder_benchmark

    seed_tuple = tuple(int(s.strip()) for s in seeds.split(",") if s.strip())
    console.rule("[bold]CellGemma Multi-Decoder Benchmark (Gate 3 / V5)[/bold]")
    payload = run_multidecoder_benchmark(
        seeds=seed_tuple,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        temperature=temperature,
        out_json=Path(out_json),
        out_md=Path(out_md),
        force_rerun=force,
    )
    t3a = payload["track3a_small_molecules"]
    dh = payload["track3b_dong_cytokines"]["hypotheses"]
    console.print(
        f"Track 3A Small-Mol Passing Decoders: [bold]{', '.join(t3a['passing_decoders']) or 'none (0/4)'}[/bold]"
    )
    console.print(
        f"Track 3B Dong Calibration: [bold]{dh['track3b_calibration_verdict']}[/bold] | "
        f"D1 Variance: [bold]{dh['d1_variance_vs_parse']['verdict']}[/bold] | "
        f"D3 Triple: [bold]{dh['d3_triple_storm_rescue']['verdict']}[/bold] | "
        f"D4 Spec: [bold]{dh['d4_specificity_control']['verdict']}[/bold]"
    )
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@cellgemma_app.command("immunome-atlas")
def cellgemma_immunome_atlas(
    seed: int = typer.Option(42, "--seed", help="PRNG seed for Stage-1 generation."),
    max_new_tokens: int = typer.Option(512, "--max-new-tokens", help="Stage-1 token cap."),
    batch_size: int = typer.Option(4, "--batch-size", help="Batched prompts per forward pass."),
    temperature: float = typer.Option(0.7, "--temperature", help="Sampling temperature."),
    out_json: str = typer.Option(
        "exports/cellgemma_immunome_atlas.json", "--out-json", help="JSON output."
    ),
    out_md: str = typer.Option(
        "exports/cellgemma-immunome-atlas-report.md", "--out-md", help="Markdown report."
    ),
    force: bool = typer.Option(False, "--force", help="Bypass cached CellGemma predictions."),
) -> None:
    """Run PREREG-CELLGEMMA-IMMUNOME-ATLAS-2026-V6 (6 lineages + 8 donors, parse + dong)."""
    from vitiligo.cellgemma.immunome_atlas import run_immunome_atlas

    console.rule("[bold]CellGemma Phase B: Dual-Decoder Vitiligo Immunome Atlas (V6)[/bold]")
    payload = run_immunome_atlas(
        seed=seed,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        temperature=temperature,
        output_json=Path(out_json),
        output_md=Path(out_md),
        force_rerun=force,
    )
    t4a = payload["track4a_summary"]
    t4b = payload["track4b_summary"]
    console.print(
        f"Completed [bold]{payload['n_total_runs']}[/bold] dual-decoder runs "
        f"(Track 4A: {payload['n_track4a_runs']}, Track 4B: {payload['n_track4b_runs']})"
    )
    console.print(
        f"H-I1 Concordance: [bold]{t4a['h_i1_dual_decoder_concordance']['verdict']}[/bold] "
        f"(r={t4a['h_i1_dual_decoder_concordance']['ifn_jak_pearson_r']:+.3f}) | "
        f"H-I2a IL1B Myeloid: [bold]{t4a['h_i2a_il1b_myeloid_specificity']['verdict']}[/bold] | "
        f"H-I2b Treg Sel: [bold]{t4a['h_i2b_treg_selectivity']['verdict']}[/bold] | "
        f"H-I3 Gamma-c: [bold]{t4a['h_i3_gamma_c_lineage_redundancy']['verdict']}[/bold]"
    )
    console.print(
        f"H-I4 Validated Donor Shifts: [bold]{t4b['n_validated_donor_shifts']}[/bold] | "
        f"H-I5 Variance: [bold]{t4b['h_i5_inter_donor_variance']['verdict']}[/bold]"
    )
    console.print(f"Report written to [cyan]{out_md}[/cyan] and [cyan]{out_json}[/cyan]")


@ingest_app.command("vitiligo-as-outcome")
def ingest_vitiligo_as_outcome() -> None:
    """Hold the cancer immunotherapy trials in which vitiligo appeared.

    Checkpoint blockade and melanoma vaccines cause depigmentation through the
    same mechanism as the disease, and it predicts durable response. Marked
    ``scope: vitiligo_outcome`` and excluded from every vitiligo figure,
    because the disease being treated is a cancer.
    """
    settings = get_settings()
    console.rule("[bold]Vitiligo as an outcome of immunotherapy[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print("[dim]Not vitiligo trials: the disease treated is a cancer.[/dim]")
    console.print()

    stats = run_vitiligo_outcome_ingestion()

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("geo")
def ingest_geo(
    query: str = typer.Option(
        GEO_DEFAULT_QUERY,
        "--query",
        "-q",
        help="GEO DataSets search expression.",
    ),
    batch_size: int = typer.Option(100, "--batch-size", "-b", help="UIDs per esearch page."),
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap total records."),
) -> None:
    """Search NCBI GEO and persist series metadata (GSE) into the local store."""
    settings = get_settings()
    console.rule("[bold]GEO ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_geo_ingestion(query=query, batch_size=batch_size, limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("ctgov")
def ingest_ctgov(
    query: str = typer.Option(
        CTGOV_DEFAULT_QUERY,
        "--query",
        "-q",
        help="ClinicalTrials.gov condition query.",
    ),
    page_size: int = typer.Option(100, "--page-size", "-p", help="Studies per request (max 1000)."),
    limit: int | None = typer.Option(
        None, "--limit", "-l", help="Cap total trials (smoke testing)."
    ),
) -> None:
    """Fetch vitiligo trials from ClinicalTrials.gov v2 and persist them."""
    settings = get_settings()
    console.rule("[bold]ClinicalTrials.gov ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_ctgov_ingestion(query=query, page_size=page_size, limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("jak-class")
def ingest_jak_class(
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap trials per drug."),
) -> None:
    """Import every ClinicalTrials.gov trial of a JAK inhibitor, in any disease.

    These are marked ``scope: jak_class`` and are not vitiligo trials. They
    are held because the drug class is the one this project models, and
    because 428 of them have posted results against 65 in the whole vitiligo
    corpus. Counts about vitiligo filter them out.
    """
    settings = get_settings()
    console.rule("[bold]JAK inhibitor class[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Drugs:    [yellow]{', '.join(JAK_INHIBITORS)}[/yellow]")
    console.print("[dim]Marked scope=jak_class; not counted as vitiligo trials.[/dim]")
    console.print()

    stats = run_jak_class_ingestion(limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("prior-drugs")
def ingest_prior_drugs(
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap trials per drug."),
) -> None:
    """Import trials of the drugs this project holds vitiligo priors for.

    Restricted to skin and autoimmune disease, and checked against the
    conditions each record carries rather than the search that found it:
    methotrexate and fluorouracil are chemotherapy drugs, and without that
    check 1,579 oncology trials arrive, 420 of them breast cancer.

    Marked ``scope: derm_drug``; not counted as vitiligo trials.
    """
    settings = get_settings()
    console.rule("[bold]Prior drugs, in skin disease[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Drugs:    [yellow]{len(PRIOR_DRUGS)}[/yellow] from the project's drug priors")
    console.print("[dim]Marked scope=derm_drug; not counted as vitiligo trials.[/dim]")
    console.print()

    stats = run_prior_drug_ingestion(limit=limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("euctr")
def ingest_euctr(
    query: str = typer.Option(
        EUCTR_DEFAULT_QUERY,
        "--query",
        "-q",
        help="EU CTR / CTIS medical-condition query.",
    ),
    page_size: int = typer.Option(50, "--page-size", "-p", help="Records per page."),
    limit: int | None = typer.Option(
        None, "--limit", "-l", help="Cap total trials (smoke testing)."
    ),
    skip_details: bool = typer.Option(
        False,
        "--skip-details/--with-details",
        help="Skip the per-trial /retrieve detail call (faster but loses eligibility + objective).",
    ),
) -> None:
    """Fetch vitiligo trials from the EU CTR (CTIS) public API and persist them."""
    settings = get_settings()
    console.rule("[bold]EU CTR (CTIS) ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_euctr_ingestion(
        query=query,
        page_size=page_size,
        limit=limit,
        with_details=not skip_details,
    )

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("gwas")
def ingest_gwas(
    trait: str = typer.Option(
        "vitiligo", "--trait", "-t", help="Keep associations whose trait mentions this."
    ),
) -> None:
    """Import inherited variants associated with the trait from the GWAS Catalog.

    Genotype is fixed at conception, so an association cannot run the other
    way: this is the one observational evidence that reverse causation cannot
    explain. It is still an association with a variant near a gene, not proof
    that the gene's function matters.
    """
    console.rule("[bold]Ingest[/bold] — GWAS Catalog")
    console.print("[dim]Downloading the release file (tens of MB) and filtering it…[/dim]")
    stats = run_gwas_ingestion(trait_query=trait)
    _print_ingest_stats(stats)


@ingest_app.command("reporter")
def ingest_reporter(
    query: str = typer.Option("vitiligo", "--query", "-q", help="NIH RePORTER text search."),
) -> None:
    """Import NIH-funded projects: what is being attempted now, and by whom.

    Grants are plans, not findings. They say nothing about whether a treatment
    works, and are never counted as evidence; they are here to show the
    pipeline years before publication, and to name people working on a
    question today.
    """
    console.rule("[bold]Ingest[/bold] — NIH RePORTER")
    stats = run_reporter_ingestion(query=query)
    _print_ingest_stats(stats)


@ingest_app.command("isrctn")
def ingest_isrctn(
    query: str = typer.Option("vitiligo", "--query", "-q", help="ISRCTN search term."),
) -> None:
    """Import trials from ISRCTN, which registers studies ClinicalTrials.gov does not.

    ISRCTN matches the word anywhere, so most results only mention vitiligo in
    their exclusion criteria; only trials whose condition or title is the
    disease are kept. Investigators' names and contact details are removed
    before anything is stored.
    """
    console.rule("[bold]Ingest[/bold] — ISRCTN")
    stats = run_isrctn_ingestion(query=query)
    _print_ingest_stats(stats)


@ingest_app.command("opentargets")
def ingest_opentargets(
    query: str = typer.Option(
        OPENTARGETS_DEFAULT_QUERY,
        "--query",
        "-q",
        help="Disease query for Open Targets resolution.",
    ),
    efo_id: str | None = typer.Option(
        None,
        "--efo-id",
        help="Skip resolution and use this EFO id directly (e.g. EFO_0004208).",
    ),
    target_limit: int = typer.Option(
        DEFAULT_TARGET_LIMIT,
        "--target-limit",
        help="Max associated targets to persist (drugs are fetched in full).",
    ),
) -> None:
    """Fetch vitiligo drug and target priors from Open Targets."""
    settings = get_settings()
    console.rule("[bold]Open Targets ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Query:    [yellow]{query}[/yellow]")
    if efo_id:
        console.print(f"EFO id:   [magenta]{efo_id}[/magenta]")
    console.print()

    stats = run_opentargets_ingestion(query=query, efo_id=efo_id, target_limit=target_limit)

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("ictrp")
def ingest_ictrp(
    file: str = typer.Argument(..., help="Path to an ICTRP XML export file."),
    limit: int | None = typer.Option(
        None,
        "--limit",
        "-l",
        help="Cap total records (smoke testing).",
    ),
    keep_duplicates: bool = typer.Option(
        False,
        "--keep-duplicates/--skip-duplicates",
        help="Keep trials that duplicate ctgov/euctr records (default: skip).",
    ),
    require_vitiligo: bool = typer.Option(
        False,
        "--require-vitiligo",
        help="Drop records whose condition or title does not name vitiligo.",
    ),
) -> None:
    """Import vitiligo trials from a WHO ICTRP XML export file.

    Export from https://trialsearch.who.int/ → Export results to XML.

    Every record is kept: the export is already the result of ICTRP's own
    disease search. Pass --require-vitiligo for a broader export.
    """
    settings = get_settings()
    xml_path = Path(file)
    console.rule("[bold]WHO ICTRP (XML) ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"File:     [yellow]{xml_path}[/yellow]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_ictrp_ingestion(
        file=xml_path,
        skip_duplicates=not keep_duplicates,
        limit=limit,
        require_vitiligo=require_vitiligo,
    )

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


def _cited_lead_ids() -> list[str]:
    """Registry ids the corpus cites that no registry we read has given us.

    ``reports.cited_trials`` already finds these. It also separates the leads
    whose citing paper is about vitiligo from the ones where the word merely
    sits near the number — a review of cell-sheet therapies cites sixteen
    Japanese trial numbers in passing. Both groups are resolved here, because
    the record itself settles what the uncertain ones are: it states the
    condition the trial was registered under, which a citation cannot.
    """
    from vitiligo.reports.cited_trials import scan

    init_db()
    with session_scope() as session:
        documents = list(session.exec(select(Document)).all())
        known = [t.source_id for t in session.exec(select(Trial)).all()]
    return [lead.identifier for lead in scan(documents, known)]


@ingest_app.command("ictrp-search")
def ingest_ictrp_search(
    term: str = typer.Option("vitiligo", "--term", "-t", help="What to search ICTRP for."),
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap records (smoke testing)."),
    keep_duplicates: bool = typer.Option(
        False,
        "--keep-duplicates/--skip-duplicates",
        help="Keep trials that duplicate ctgov/euctr records (default: skip).",
    ),
    require_vitiligo: bool = typer.Option(
        False,
        "--require-vitiligo",
        help="Drop records whose condition or title does not name the disease.",
    ),
) -> None:
    """Search WHO ICTRP and import every trial it returns.

    Reaches CTRI, ChiCTR, IRCT, ITMCTR, JPRN, PACTR, TCTR, ANZCTR and the
    rest of the network — registries that publish no API of their own. The
    export is cached with its contact columns removed, so no investigator's
    name, address, telephone number or email is stored.
    """
    settings = get_settings()
    console.rule("[bold]WHO ICTRP (search) ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Search:   [yellow]{term}[/yellow]")
    console.print()

    stats = run_ictrp_search_ingestion(
        term=term,
        skip_duplicates=not keep_duplicates,
        limit=limit,
        require_vitiligo=require_vitiligo,
    )

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


@ingest_app.command("ictrp-ids")
def ingest_ictrp_ids(
    trial_ids: list[str] | None = typer.Argument(  # noqa: B008 (variadic arguments are lists)
        None,
        help="Registry ids, e.g. CTRI/2017/05/008692 ChiCTR2000036712.",
    ),
    from_file: str | None = typer.Option(
        None,
        "--from-file",
        "-f",
        help="Read ids from a file, one per line (# comments allowed).",
    ),
    cited: bool = typer.Option(
        False,
        "--cited",
        help="Use the registry ids cited by papers already in the corpus.",
    ),
    keep_duplicates: bool = typer.Option(
        False,
        "--keep-duplicates/--skip-duplicates",
        help="Keep trials that duplicate ctgov/euctr records (default: skip).",
    ),
    any_condition: bool = typer.Option(
        False,
        "--any-condition",
        help="Keep records not registered under vitiligo (default: skip them).",
    ),
    refresh: bool = typer.Option(
        False,
        "--refresh",
        help="Re-fetch pages already in the raw cache.",
    ),
) -> None:
    """Resolve registry ids against the WHO ICTRP record pages.

    The route to registries with no API of their own — CTRI, ChiCTR, IRCT,
    PACTR — so a trial a paper cites by id becomes a record. Contact names,
    addresses and phone numbers are removed before anything is stored.
    """
    settings = get_settings()
    ids = list(trial_ids or [])
    if from_file:
        for line in Path(from_file).read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                ids.append(line)
    if cited:
        ids.extend(_cited_lead_ids())

    ids = list(dict.fromkeys(ids))
    if not ids:
        console.print("[red]No trial ids given. Pass ids, --from-file or --cited.[/red]")
        raise typer.Exit(code=1)

    console.rule("[bold]WHO ICTRP (record pages) resolution[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"Ids:      [magenta]{len(ids)}[/magenta]")
    console.print()

    stats = run_ictrp_resolution(
        ids,
        skip_duplicates=not keep_duplicates,
        refresh=refresh,
        require_vitiligo=not any_condition,
    )

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)
    missing = len(ids) - stats.fetched
    if missing > 0:
        console.print(f"[yellow]{missing} id(s) ICTRP does not hold.[/yellow]")


@ingest_app.command("drugbank")
def ingest_drugbank(
    file: str = typer.Argument(..., help="Path to DrugBank full-database XML or .zip export."),
    query: str = typer.Option(
        DRUGBANK_DEFAULT_QUERY,
        "--query",
        "-q",
        help="Text filter for vitiligo relevance (searches indication, mechanism, names).",
    ),
    limit: int | None = typer.Option(
        None,
        "--limit",
        "-l",
        help="Cap matching drugs (targets from those drugs are still emitted).",
    ),
    no_seed: bool = typer.Option(
        False,
        "--no-seed-from-opentargets",
        help="Do not also include DrugBank drugs matching Open Targets drug names.",
    ),
) -> None:
    """Import vitiligo drug/target priors from a local DrugBank XML export.

    Requires an academic DrugBank account to download the full database from
    https://go.drugbank.com/releases/latest (Export → all-full-database).
    """
    settings = get_settings()
    xml_path = Path(file)
    console.rule("[bold]DrugBank (XML) ingestion[/bold]")
    console.print(f"Database: [cyan]{settings.resolved_db_path}[/cyan]")
    console.print(f"File:     [yellow]{xml_path}[/yellow]")
    console.print(f"Query:    [magenta]{query}[/magenta]")
    if limit:
        console.print(f"Limit:    [magenta]{limit}[/magenta] (smoke test)")
    console.print()

    stats = run_drugbank_ingestion(
        file=xml_path,
        query=query,
        seed_from_opentargets=not no_seed,
        limit=limit,
    )

    console.print()
    console.rule("[bold green]Done[/bold green]")
    _print_ingest_stats(stats)


# --------------------------------------------------------------------- db


@db_app.command("init")
def db_init() -> None:
    """Create the database schema if it does not exist."""
    init_db()
    settings = get_settings()
    console.print(f"Initialized schema at [cyan]{settings.resolved_db_path}[/cyan]")


@db_app.command("stats")
def db_stats() -> None:
    """Print a summary of stored documents and ingestion runs."""
    init_db()
    with session_scope() as session:
        total_docs = session.exec(select(func.count()).select_from(Document)).one()
        by_source = session.exec(
            select(Document.source, func.count()).group_by(Document.source)
        ).all()
        latest_runs = session.exec(
            select(IngestionRun).order_by(col(IngestionRun.started_at).desc()).limit(5)
        ).all()

    console.rule("[bold]Document store[/bold]")
    console.print(f"Total documents: [cyan]{total_docs}[/cyan]")

    if by_source:
        sources_table = Table(title="By source", show_header=True, header_style="bold")
        sources_table.add_column("Source")
        sources_table.add_column("Count", justify="right")
        for source, count in by_source:
            label = source.value if isinstance(source, SourceKind) else str(source)
            sources_table.add_row(label, str(count))
        console.print(sources_table)

    if latest_runs:
        runs_table = Table(title="Recent ingestion runs", show_header=True, header_style="bold")
        runs_table.add_column("ID", justify="right")
        runs_table.add_column("Source")
        runs_table.add_column("Status")
        runs_table.add_column("Found", justify="right")
        runs_table.add_column("Inserted", justify="right")
        runs_table.add_column("Updated", justify="right")
        runs_table.add_column("Started")
        for run in latest_runs:
            src = run.source
            runs_table.add_row(
                str(run.id),
                src.value if hasattr(src, "value") else str(src),
                run.status,
                str(run.total_found or "-"),
                str(run.inserted),
                str(run.updated),
                run.started_at.strftime("%Y-%m-%d %H:%M:%S"),
            )
        console.print(runs_table)

    _print_other_stores()


def _print_other_stores() -> None:
    """The stores that are not documents: other tables, and files on disk."""
    from vitiligo.sources.geo_files import cache_summary as geo_cache_summary
    from vitiligo.sources.raw_cache import cache_summary as raw_cache_summary
    from vitiligo.storage import (
        DocumentChunk,
        Embedding,
        GeneticAssociation,
        Prior,
        ResearchProject,
    )

    with session_scope() as session:
        counts = [
            (label, int(session.exec(select(func.count()).select_from(model)).one() or 0))
            for label, model in (
                ("trials", Trial),
                ("drug and target priors", Prior),
                ("genetic associations", GeneticAssociation),
                ("funded research projects", ResearchProject),
                ("embeddings (title+abstract)", Embedding),
                ("passages (full text)", DocumentChunk),
            )
        ]
    other = Table(title="Other stores", show_header=True, header_style="bold")
    other.add_column("What")
    other.add_column("Rows", justify="right")
    for label, count in counts:
        other.add_row(label, f"{count:,}")
    console.print(other)

    db_path = get_settings().resolved_db_path
    geo, raw = geo_cache_summary(), raw_cache_summary()
    files = Table(title="Files on disk", show_header=True, header_style="bold")
    files.add_column("Store")
    files.add_column("Contents")
    files.add_column("Size", justify="right")
    files.add_row(
        "corpus database",
        str(db_path),
        f"{(db_path.stat().st_size / 1e6 if db_path.is_file() else 0):,.0f} MB",
    )
    files.add_row(
        "GEO data cache",
        f"{geo['files']:,} files from {geo['series']} series",
        f"{int(geo['bytes']) / 1e9:,.2f} GB",
    )
    files.add_row(
        "raw source payloads",
        f"{raw['payloads']:,} from {raw['sources']} sources",
        f"{int(str(raw['bytes'])) / 1e6:,.1f} MB",
    )
    console.print(files)


@db_app.command("sample")
def db_sample(
    n: int = typer.Option(3, "--n", "-n", help="How many sample documents to show."),
) -> None:
    """Print a few documents as a sanity check."""
    init_db()
    with session_scope() as session:
        docs = session.exec(select(Document).limit(n)).all()

    if not docs:
        console.print("[yellow]No documents in the store yet.[/yellow]")
        return

    for doc in docs:
        console.rule(f"[bold]{doc.source.value}:{doc.source_id}[/bold]")
        console.print(f"[bold]Title:[/bold] {doc.title}")
        console.print(f"[bold]Journal:[/bold] {doc.journal}  [bold]Year:[/bold] {doc.year}")
        console.print(f"[bold]DOI:[/bold] {doc.doi}")
        if doc.mesh_terms:
            console.print(f"[bold]MeSH:[/bold] {', '.join(doc.mesh_terms[:8])}")
        if doc.abstract:
            preview = doc.abstract[:400] + ("..." if len(doc.abstract) > 400 else "")
            console.print(f"[bold]Abstract:[/bold] {preview}")
        console.print()


@db_app.command("repair")
def db_repair(
    apply: bool = typer.Option(
        False, "--apply", help="Write the fixes (default: dry run that only reports)."
    ),
) -> None:
    """Fix truncated titles, drop non-series GEO records, re-judge trials built from papers."""
    init_db()
    stats = repair_corpus(apply=apply)
    mode = "[green]applied[/green]" if apply else "[yellow]dry run[/yellow]"
    console.rule(f"[bold]Corpus repair[/bold] — {mode}")
    console.print(
        f"PubMed titles re-derived from stored XML: [cyan]{stats.pubmed_titles_fixed}[/cyan]"
    )
    console.print(
        f"Non-series GEO documents removed:        [cyan]{stats.geo_documents_removed}[/cyan]"
    )
    console.print(
        f"Paper trials the gate no longer admits:  [cyan]{stats.paper_trials_rejudged}[/cyan]"
    )
    console.print(
        f"Paper trials whose country was re-read:  [cyan]{stats.paper_countries_fixed}[/cyan]"
    )
    if apply:
        console.print(
            f"Embeddings dropped:                      [cyan]{stats.embeddings_dropped}[/cyan]"
        )
    for source_id, old, new in stats.title_examples:
        console.print(f"  [dim]PMID {source_id}:[/dim] {old!r} -> {new!r}")
    for source_id, title in stats.rejudged_examples:
        console.print(f"  [dim]not a trial {source_id}:[/dim] {title}")
    for source_id, before, after in stats.country_examples:
        console.print(f"  [dim]{source_id}:[/dim] {before or '[]'} -> {after}")
    if not apply:
        console.print("\n[dim]Re-run with --apply to write. Back up the database first.[/dim]")
    elif stats.embeddings_dropped:
        console.print("\n[dim]Next: vitiligo embed run  (re-embeds the repaired documents)[/dim]")


# --------------------------------------------------------------------- embed


@embed_app.command("run")
def embed_run(
    model: str = typer.Option(DEFAULT_MODEL, "--model", "-m", help="Embedding model identifier."),
    scope: str = typer.Option("title_abstract", "--scope", "-s", help="Embedding scope name."),
    batch_size: int = typer.Option(64, "--batch-size", "-b", help="Encode batch size."),
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap documents to embed."),
) -> None:
    """Encode documents that don't yet have an embedding for (model, scope)."""
    console.rule(
        f"[bold]Embedding[/bold] — model=[cyan]{model}[/cyan] scope=[yellow]{scope}[/yellow]"
    )
    stats = embed_documents(model_name=model, scope=scope, batch_size=batch_size, limit=limit)
    console.print()
    console.rule("[bold green]Done[/bold green]")
    table = Table(show_header=False, box=None)
    table.add_row("Model", stats.model)
    table.add_row("Scope", stats.scope)
    table.add_row("Embedded", str(stats.embedded))
    table.add_row("Skipped (no text)", str(stats.skipped_no_text))
    console.print(table)


@embed_app.command("full-text")
def embed_full_text_cmd(
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap documents (smoke tests)."),
    batch_size: int = typer.Option(64, "--batch-size", "-b", help="Passages per encode call."),
) -> None:
    """Chunk and embed the body of full-text papers, so search can see past the abstract."""
    from vitiligo.embed.full_text import embed_full_text

    console.rule("[bold]Full-text passages[/bold]")
    stats = embed_full_text(batch_size=batch_size, limit=limit)
    table = Table(show_header=False, box=None)
    table.add_row("Model", stats.model)
    table.add_row("Documents embedded", f"{stats.documents_embedded:,}")
    table.add_row("Passages written", f"{stats.chunks_written:,}")
    table.add_row("Unchanged (skipped)", f"{stats.documents_unchanged:,}")
    table.add_row("No body text", f"{stats.documents_without_text:,}")
    console.print(table)
    if stats.chunks_written:
        console.print("[dim]Search them with: vitiligo search --full-text[/dim]")


@embed_app.command("stats")
def embed_stats() -> None:
    """Show embedding coverage by model and scope."""
    init_db()
    with session_scope() as session:
        rows = session.exec(
            select(Embedding.model, Embedding.scope, func.count())
            .group_by(Embedding.model, Embedding.scope)
            .order_by(Embedding.model, Embedding.scope)
        ).all()

    if not rows:
        console.print("[yellow]No embeddings stored yet. Run `vitiligo embed run`.[/yellow]")
        return

    table = Table(title="Embeddings", show_header=True, header_style="bold")
    table.add_column("Model")
    table.add_column("Scope")
    table.add_column("Count", justify="right")
    for model, scope, count in rows:
        table.add_row(str(model), str(scope), str(count))
    console.print(table)


# --------------------------------------------------------------------- search


@app.command("search")
def search_cmd(
    query: str = typer.Argument(..., help="Free-text search query."),
    top_k: int = typer.Option(10, "--top-k", "-k", help="How many hits to return."),
    model: str = typer.Option(DEFAULT_MODEL, "--model", "-m", help="Embedding model identifier."),
    scope: str = typer.Option("title_abstract", "--scope", "-s", help="Embedding scope to search."),
    mode: str = typer.Option(
        "hybrid",
        "--mode",
        help="Retrieval mode: hybrid (BM25 + dense RRF), dense (BGE cosine), or bm25 (lexical).",
    ),
    full_text: bool = typer.Option(
        False,
        "--full-text",
        help="Search the body of full-text papers instead of titles and abstracts.",
    ),
    show_abstract: bool = typer.Option(
        False,
        "--show-abstract/--no-abstract",
        help="Include a short abstract excerpt in the output.",
    ),
) -> None:
    """Semantic, lexical (BM25), or hybrid RRF search over the local corpus."""
    mode_norm = mode.lower().strip()
    if mode_norm not in {"dense", "bm25", "hybrid"}:
        raise typer.BadParameter("mode must be one of: hybrid, dense, bm25")
    console.rule(f"[bold]Search ({mode_norm})[/bold] — [yellow]{query}[/yellow]")
    if full_text:
        from vitiligo.embed.search import search_full_text

        hits = search_full_text(query=query, top_k=top_k, model_name=model)
    else:
        hits = semantic_search(
            query=query,
            top_k=top_k,
            model_name=model,
            scope=scope,
            mode=mode_norm,  # type: ignore[arg-type]
        )
    if not hits:
        console.print("[yellow]No results.[/yellow]")
        return

    for rank, hit in enumerate(hits, start=1):
        doc = hit.document
        header = f"#{rank}  score={hit.score:.3f}  [cyan]{doc.source.value}:{doc.source_id}[/cyan]"
        console.rule(header, align="left")
        console.print(f"[bold]{doc.title}[/bold]")
        meta_bits: list[str] = []
        if doc.journal:
            meta_bits.append(doc.journal)
        if doc.year:
            meta_bits.append(str(doc.year))
        if doc.doi:
            meta_bits.append(f"doi:{doc.doi}")
        level = classify_document(doc)
        meta_bits.append(f"[magenta]{evidence_level_label(level)}[/magenta]")
        if meta_bits:
            console.print("  ".join(meta_bits))
        if hit.snippet:
            where = f"[dim]{hit.section}[/dim] " if hit.section else ""
            console.print(f"{where}{hit.snippet}", highlight=False)
        elif show_abstract and doc.abstract:
            preview = doc.abstract[:400] + ("..." if len(doc.abstract) > 400 else "")
            console.print(preview)
        console.print()


# --------------------------------------------------------------------- graph


@graph_app.command("seed")
def graph_seed_cmd() -> None:
    """Seed the knowledge graph from priors and trials (no LLM)."""
    init_db()
    console.rule("[bold]Knowledge graph — seed[/bold]")
    stats = seed_graph_from_structured_sources()
    table = Table(show_header=False, box=None)
    table.add_row("Entities", str(stats.entities))
    table.add_row("Edges inserted", str(stats.edges_inserted))
    table.add_row("Edges merged", str(stats.edges_merged))
    table.add_row("Edges removed", str(stats.edges_removed))
    console.print(table)


@graph_app.command("seed-evidence")
def graph_seed_evidence_cmd() -> None:
    """Add graph edges that rest on measurements, not on database listings.

    The structured seed records what Open Targets and the registries state.
    This adds what was measured: GWAS associations with a p-value and cohort,
    posted trial responder rates, and the mechanistic hypotheses with the rung
    of the causal ladder their evidence actually reaches.
    """
    from vitiligo.graph import seed_graph_from_evidence

    console.rule("[bold]Graph[/bold] — seed from evidence")
    stats = seed_graph_from_evidence()
    table = Table(show_header=False, box=None)
    table.add_row("Genetic associations", f"{stats.genetic_edges:,} edges")
    table.add_row("Trial outcomes", f"{stats.outcome_edges:,} edges")
    table.add_row("Results read from trial papers", f"{stats.result_edges:,} edges")
    table.add_row("Results posted to registries", f"{stats.posted_edges:,} edges")
    table.add_row("Genes expressed differently", f"{stats.expression_edges:,} edges")
    table.add_row("Mechanistic hypotheses", f"{stats.mechanism_edges:,} edges")
    table.add_row("[bold]Total new edges[/bold]", f"[bold]{stats.total_edges:,}[/bold]")
    console.print(table)
    console.print("[dim]Every edge here is marked observed and carries its causal level.[/dim]")


@graph_app.command("stats")
def graph_stats_cmd() -> None:
    """Show knowledge graph statistics."""
    init_db()
    summary = summarize_graph()
    total = summary["total"]
    entities = next((r.count for r in total if r.label == "entities"), 0)
    edges = next((r.count for r in total if r.label == "edges"), 0)
    console.rule("[bold]Knowledge graph[/bold]")
    console.print(f"Entities: [cyan]{entities}[/cyan]  Edges: [cyan]{edges}[/cyan]")
    if summary["by_kind"]:
        kind_table = Table(title="Entities by kind", show_header=True, header_style="bold")
        kind_table.add_column("Kind")
        kind_table.add_column("Count", justify="right")
        for row in summary["by_kind"]:
            kind_table.add_row(row.label, str(row.count))
        console.print(kind_table)
    if summary["by_predicate"]:
        pred_table = Table(title="Edges by predicate", show_header=True, header_style="bold")
        pred_table.add_column("Predicate")
        pred_table.add_column("Count", justify="right")
        for row in summary["by_predicate"]:
            pred_table.add_row(row.label, str(row.count))
        console.print(pred_table)

    # What kind of statement each edge is. An asserted edge is a source's
    # listing; an observed one has a measurement and a rung behind it.
    if summary.get("by_claim"):
        claim_table = Table(title="Edges by claim", show_header=True, header_style="bold")
        claim_table.add_column("Claim")
        claim_table.add_column("Count", justify="right")
        claim_table.add_column("Meaning")
        meanings = {
            "asserted": "a database or registry states it",
            "observed": "a measurement was made and reported",
        }
        for row in summary["by_claim"]:
            claim_table.add_row(row.label, str(row.count), meanings.get(row.label, ""))
        console.print(claim_table)
    if summary.get("by_causal_level"):
        causal_table = Table(
            title="Observed edges by causal level", show_header=True, header_style="bold"
        )
        causal_table.add_column("Level")
        causal_table.add_column("Count", justify="right")
        for row in summary["by_causal_level"]:
            causal_table.add_row(row.label, str(row.count))
        console.print(causal_table)


@graph_app.command("search")
def graph_search_cmd(
    query: str = typer.Argument(..., help="Entity name or fragment."),
    limit: int = typer.Option(20, "--limit", "-l"),
) -> None:
    """Search graph entities by name."""
    init_db()
    rows = search_entities(query, limit=limit)
    if not rows:
        console.print("[yellow]No entities match.[/yellow]")
        return
    for entity in rows:
        kind = entity.kind.value if hasattr(entity.kind, "value") else str(entity.kind)
        console.print(f"[cyan]{kind}[/cyan]:{entity.key} — [bold]{entity.name}[/bold]")


@graph_app.command("neighbors")
def graph_neighbors_cmd(
    name_or_key: str = typer.Argument(..., help="Entity name or normalized key."),
    hops: int = typer.Option(1, "--hops", "-h", min=1, max=2),
    limit: int = typer.Option(30, "--limit", "-l"),
) -> None:
    """Show edges adjacent to an entity."""
    init_db()
    edges = get_neighbors(name_or_key, hops=hops, limit=limit)
    if not edges:
        console.print("[yellow]No neighbors found (try `vitiligo graph seed` first).[/yellow]")
        return
    for edge in edges:
        console.print(
            f"[bold]{edge.subject_name}[/bold] ({edge.subject_kind}) "
            f"—[{edge.predicate}]→ "
            f"[bold]{edge.object_name}[/bold] ({edge.object_kind}) "
            f"[dim]conf={edge.confidence:.2f} {edge.extraction_method}[/dim]"
        )


@graph_app.command("release")
def graph_release_cmd(
    out: str = typer.Option("data/release/knowledge-graph", help="The directory to write."),
) -> None:
    """Write the graph as a reusable dataset, within each source's terms.

    Entities, relations and evidence as JSON Lines, CC BY 4.0; what rests on
    WHO ICTRP alone in ictrp/, under WHO's terms; what comes from ChEMBL and
    DrugCentral in share-alike/, under CC BY-SA 4.0. A sentence quoted from a
    paper is included only where the paper's licence allows it.
    """
    from pathlib import Path

    from vitiligo.graph.export import export_release
    from vitiligo.sources.pmc import article_licences
    from vitiligo.storage.models import Document

    init_db()
    with session_scope() as session:
        papers = {
            str(meta["pmid"]): str(meta["pmcid"])
            for meta in (d.raw_metadata or {} for d in session.exec(select(Document)).all())
            if meta.get("pmid") and meta.get("pmcid")
        }
    by_article = article_licences(sorted(set(papers.values())))
    stats = export_release(
        Path(out), {pmid: by_article.get(pmcid) for pmid, pmcid in papers.items()}
    )
    table = Table(show_header=False, box=None)
    for label, value in (
        ("Entities", stats.entities),
        ("Relations", stats.relations),
        ("Evidence", stats.evidence),
        ("Sentences quoted", stats.quoted),
        ("ICTRP relations", stats.ictrp_relations),
        ("ICTRP evidence", stats.ictrp_evidence),
        ("Share-alike relations", stats.share_alike_relations),
        ("Share-alike evidence", stats.share_alike_evidence),
        ("Left out (DrugBank)", stats.dropped),
    ):
        table.add_row(label, f"{value:,}")
    console.print(table)
    console.print(f"Written to [cyan]{out}[/cyan]")


@graph_app.command("refresh")
def graph_refresh_cmd() -> None:
    """Bring the layers sources keep updating to what they say now, fetching nothing.

    Trial statuses and phases from the registry records held; co-expression
    pairs with the sign of their correlation, from the cache; single-cell
    lineage expression from the current profile; and curated database
    annotations labelled asserted. A relation a step leaves unchanged keeps its
    id; run `vitiligo graph release` after it.
    """
    from vitiligo.graph.enrich_release import (
        assert_curated_annotations,
        seed_patient_coexpression_edges,
        seed_single_cell_lineage_expression,
    )
    from vitiligo.graph.seed import refresh_trial_records

    init_db()
    with session_scope() as session:
        trials = refresh_trial_records(session)
        relabelled = assert_curated_annotations(session)
        coexpression = seed_patient_coexpression_edges(session)
        single_cell = seed_single_cell_lineage_expression(session)
    table = Table(show_header=False, box=None)
    for label, value in (
        ("Trial rows brought up to date", trials),
        ("Curated annotations labelled asserted", relabelled),
        ("Co-expression edges inserted", coexpression),
        ("Single-cell edges added", single_cell["sc_expressed_in_added"]),
        ("Single-cell edges removed", single_cell["sc_expressed_in_removed"]),
    ):
        table.add_row(label, f"{value:,}")
    console.print(table)


@graph_app.command("enrich")
def graph_enrich_cmd(
    min_corr: float = typer.Option(
        0.70, "--min-corr", help="Minimum Pearson |r| for patient co-expression."
    ),
) -> None:
    """Enrich the graph with patient biopsy co-expression and canonical pathway hierarchies."""
    from vitiligo.graph.enrich_release import enrich_knowledge_graph

    init_db()
    results = enrich_knowledge_graph(min_abs_r=min_corr)
    console.print(
        f"Enriched graph with [bold green]{results['hierarchy']['pathways']}[/bold green] pathways, "
        f"[bold green]{results['hierarchy']['cell_types']}[/bold green] cell types, "
        f"[bold green]{results['hierarchy']['hierarchy_edges']}[/bold green] functional hierarchy edges, and "
        f"[bold green]{results['coexpression_edges_inserted']:,}[/bold green] patient punch biopsy co-expression edges."
    )


@graph_app.command("export")
def graph_export_cmd(
    output: str = typer.Option(
        None,
        "--output",
        "-o",
        help="Write JSON snapshot to this path (default: stdout).",
    ),
    edge_limit: int | None = typer.Option(
        None,
        "--edge-limit",
        help="Cap edges exported (default: all).",
    ),
) -> None:
    """Export the knowledge graph as JSON for expert review or archival."""
    import json
    from pathlib import Path

    init_db()
    snapshot = export_graph_snapshot(edge_limit=edge_limit)
    text = json.dumps(snapshot, indent=2)

    if output:
        path = Path(output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        console.print(
            f"[green]Exported[/green] {len(snapshot['entities'])} entities, "
            f"{len(snapshot['edges'])} edges -> [cyan]{path}[/cyan]"
        )
    else:
        console.print(text)


# --------------------------------------------------------------------- priors


@priors_app.command("stats")
def priors_stats() -> None:
    """High-level statistics over the priors table."""
    init_db()
    summary = summarize_priors()
    console.rule("[bold]Priors store[/bold]")
    total = summary["total"][0].count if summary["total"] else 0
    console.print(f"Total priors: [cyan]{total}[/cyan]")

    if total == 0:
        console.print(
            "[yellow]No priors yet. Run `vitiligo ingest opentargets` or `vitiligo ingest drugbank`.[/yellow]"
        )
        return

    console.print()
    console.print("[bold]By kind[/bold]")
    for row in summary["by_kind"]:
        console.print(f"  {row.label}: [cyan]{row.count}[/cyan]")

    if summary.get("by_clinical_stage"):
        console.print()
        console.print("[bold]Drug clinical stages[/bold]")
        for row in summary["by_clinical_stage"]:
            console.print(f"  {row.label}: [cyan]{row.count}[/cyan]")


@priors_app.command("sample")
def priors_sample(
    kind: str = typer.Option("drug", "--kind", help="drug | target"),
    limit: int = typer.Option(10, "--limit", "-l"),
) -> None:
    """Show a sample of stored priors."""
    init_db()
    if kind == "drug":
        rows = list_drug_priors(limit=limit)
    elif kind == "target":
        rows = list_target_priors(limit=limit)
    else:
        console.print("[red]kind must be 'drug' or 'target'[/red]")
        raise typer.Exit(code=2)

    if not rows:
        console.print(
            "[yellow]No priors found. Run `vitiligo ingest opentargets` or `vitiligo ingest drugbank`.[/yellow]"
        )
        return

    console.rule(f"[bold]Sample {kind} priors[/bold]")
    for p in rows:
        score = f" score={p.score:.3f}" if p.score is not None else ""
        stage = f" stage={p.clinical_stage}" if p.clinical_stage else ""
        console.print(f"[cyan]{p.source_id}[/cyan] {p.name}{score}{stage}")


# --------------------------------------------------------------------- trials


@trials_app.command("sources")
def trials_sources(
    trial: str = typer.Argument(..., help="A trial id, pmid:..., or doi:..."),
) -> None:
    """Print a trial's results sources as read while curating, tables numbered."""
    from vitiligo.trials.curated_results import Sources, render, worklist

    with session_scope() as session:
        item = next((i for i in worklist(session) if i["trial"] == trial), None)
        if item is None:
            console.print(f"[yellow]{trial} has no source in the store.[/yellow]")
            raise typer.Exit(1)
        console.print(item["title"], markup=False)
        console.print(render(Sources(session), item["sources"]), markup=False, highlight=False)


@trials_app.command("verify-results")
def trials_verify_results() -> None:
    """Check every curated trial result against its source; list every failure."""
    from vitiligo.trials.curated_results import Sources, records, verify, worklist

    with session_scope() as session:
        sources = Sources(session)
        curated = list(records())
        failures = 0
        values = 0
        for record in curated:
            values += len(record.get("values") or [])
            for problem in verify(record, sources):
                failures += 1
                console.print(f"[red]{record['trial']}[/red] {problem}", highlight=False)
        to_read = len(worklist(session))
    console.print(
        f"{len(curated)} of {to_read} trials curated, {values} values, "
        f"{'[green]no failures[/green]' if not failures else f'[red]{failures} failures[/red]'}"
    )
    if failures:
        raise typer.Exit(1)


@trials_app.command("registry-results")
def trials_registry_results() -> None:
    """Parse every vitiligo trial's posted registry results; check them against its papers."""
    from vitiligo.trials.curated_results import (
        REGISTRY,
        records,
        registry_results,
        unmatched_primary,
    )

    with session_scope() as session:
        posted = registry_results(session)
    REGISTRY.write_text("".join(json.dumps(item, ensure_ascii=False) + "\n" for item in posted))
    console.print(f"{len(posted)} trials' posted results written to {REGISTRY}")
    curated = list(records())
    for item in posted:
        trial = item["trial"]
        mine = [r for r in curated if r["trial"] == trial or trial in (r.get("linked") or [])]
        if not any(r.get("values") for r in mine):
            continue
        tally = unmatched_primary(item, mine)
        posted_numbers = sum(n for _, n, _ in tally)
        carried = posted_numbers - sum(len(m) for _, _, m in tally)
        console.print(
            f"{trial}: {carried} of {posted_numbers} primary-outcome numbers in its papers"
        )
        for title, n, missing in tally:
            if missing:
                shown = ", ".join(missing[:6]) + (" ..." if len(missing) > 6 else "")
                console.print(f"  {title}: {len(missing)} of {n} not ({shown})", markup=False)


@trials_app.command("compare-results")
def trials_compare_results() -> None:
    """Compare the blind re-extraction with the first pass, field by field."""
    from vitiligo.trials.curated_results import BLIND, compare, records

    second = list(records(BLIND))
    result = compare(list(records()), second)
    console.print(f"{result.trials} of {len(second)} re-extracted trials found in the first pass")
    for title, table in (("trial", result.trial_fields), ("paired value", result.value_fields)):
        for name, (same, differ, alone) in table.items():
            console.print(
                f"  {title} {name}: {same} agree, {differ} differ, {alone} recorded by one reader only"
            )
    console.print(
        f"values with numbers: {result.first} first, {result.second} second, {result.paired} paired "
        f"({result.paired / max(result.first, 1):.0%} of the first, "
        f"{result.paired / max(result.second, 1):.0%} of the second)"
    )
    console.print(
        f"values without numbers: {result.first_qualitative} first, {result.second_qualitative} second, "
        f"{result.paired_qualitative} of the second citing a sentence the first also cited"
    )


@trials_app.command("stats")
def trials_stats() -> None:
    """High-level statistics over the trials table."""
    init_db()
    summary = summarize_trials()
    console.rule("[bold]Trials store[/bold]")
    total = summary["total"][0].count if summary["total"] else 0
    console.print(f"Total trials: [cyan]{total}[/cyan]")

    if total == 0:
        console.print(
            "[yellow]No trials yet. Run `vitiligo ingest ctgov` or `vitiligo ingest euctr`.[/yellow]"
        )
        return

    if summary.get("by_source"):
        src_table = Table(title="By source", show_header=True, header_style="bold")
        src_table.add_column("Source")
        src_table.add_column("Count", justify="right")
        for row in summary["by_source"]:
            src_table.add_row(row.label, str(row.count))
        console.print(src_table)

    if summary["by_status"]:
        status_table = Table(title="By status", show_header=True, header_style="bold")
        status_table.add_column("Status")
        status_table.add_column("Count", justify="right")
        for row in summary["by_status"]:
            status_table.add_row(row.label, str(row.count))
        console.print(status_table)

    if summary["by_results"]:
        results_table = Table(title="Reported results", show_header=True, header_style="bold")
        results_table.add_column("Has results")
        results_table.add_column("Count", justify="right")
        for row in summary["by_results"]:
            results_table.add_row(row.label, str(row.count))
        console.print(results_table)


@trials_app.command("sample")
def trials_sample(
    n: int = typer.Option(3, "--n", "-n", help="How many sample trials to show."),
) -> None:
    """Print a few trials as a sanity check."""
    init_db()
    with session_scope() as session:
        rows = session.exec(select(Trial).limit(n)).all()

    if not rows:
        console.print("[yellow]No trials in the store yet.[/yellow]")
        return

    for trial in rows:
        src = trial.source
        src_label = src.value if hasattr(src, "value") else str(src)
        console.rule(f"[bold]{src_label}:{trial.source_id}[/bold]")
        console.print(f"[bold]Title:[/bold] {trial.brief_title or trial.official_title}")
        console.print(
            f"[bold]Status:[/bold] {trial.status}   [bold]Phases:[/bold] {', '.join(trial.phases) or '-'}"
        )
        if trial.conditions:
            console.print(f"[bold]Conditions:[/bold] {', '.join(trial.conditions[:6])}")
        if trial.interventions:
            ivs = [
                f"{iv.get('type', '?')}: {iv.get('name', '?')}" for iv in trial.interventions[:5]
            ]
            console.print(f"[bold]Interventions:[/bold] {' | '.join(ivs)}")
        if trial.countries:
            console.print(f"[bold]Countries:[/bold] {', '.join(trial.countries[:8])}")
        if trial.summary:
            preview = trial.summary[:400] + ("..." if len(trial.summary) > 400 else "")
            console.print(f"[bold]Summary:[/bold] {preview}")
        console.print()


@trials_app.command("search")
def trials_search(
    query: str = typer.Argument(None, help="Optional free-text term."),
    status: str | None = typer.Option(None, "--status", help="Filter by overall status."),
    phase: str | None = typer.Option(None, "--phase", help="Filter by trial phase."),
    country: str | None = typer.Option(None, "--country", help="Filter by location country."),
    source: str | None = typer.Option(
        None,
        "--source",
        help="Restrict to a single registry: ctgov | euctr | ictrp | isrctn.",
    ),
    has_results: bool | None = typer.Option(
        None, "--has-results/--no-has-results", help="Only trials with reported results."
    ),
    limit: int = typer.Option(20, "--limit", "-l", help="Max trials to display."),
) -> None:
    """Structured search over the trials table."""
    init_db()
    if source:
        try:
            sources = (TrialSourceKind(source.lower()),)
        except ValueError as exc:
            console.print(
                f"[red]Unknown source '{source}'. Allowed: ctgov, euctr, ictrp, isrctn.[/red]"
            )
            raise typer.Exit(code=2) from exc
    else:
        sources = tuple(TrialSourceKind)  # type: ignore[assignment]

    filt = TrialFilter(
        query=query,
        status=status,
        phase=phase,
        country=country,
        sources=sources,
        has_results=has_results,
        limit=limit,
    )
    rows = list_trials(filt)
    if not rows:
        console.print("[yellow]No trials match.[/yellow]")
        return

    for trial in rows:
        src = trial.source
        src_label = src.value if hasattr(src, "value") else str(src)
        console.rule(
            f"[cyan]{src_label}:{trial.source_id}[/cyan]  "
            f"[magenta]{trial.status or 'UNKNOWN'}[/magenta]  "
            f"[dim]{', '.join(trial.phases) or 'phase=-'}[/dim]",
            align="left",
        )
        console.print(f"[bold]{trial.brief_title or trial.official_title}[/bold]")
        if trial.conditions:
            console.print(f"Conditions: {', '.join(trial.conditions[:6])}")
        if trial.interventions:
            ivs = [
                f"{iv.get('type', '?')}: {iv.get('name', '?')}" for iv in trial.interventions[:4]
            ]
            console.print(f"Interventions: {' | '.join(ivs)}")
        if trial.countries:
            console.print(f"Countries: {', '.join(trial.countries[:6])}")
        console.print()


# --------------------------------------------------------------------- web


@report_app.command("candidates")
def report_candidates_cmd(
    json_out: str | None = typer.Option(
        None,
        "--json",
        help="Write machine-readable report JSON (e.g. exports/candidate-report.json).",
    ),
    markdown_out: str | None = typer.Option(
        None,
        "--markdown",
        help="Write human-readable Markdown (e.g. exports/candidate-report.md).",
    ),
    intents: str | None = typer.Option(
        None,
        "--intents",
        help="Path to an intents JSON file (default: the packaged candidate-intents.json).",
    ),
    top_n: int = typer.Option(10, "--top-n", "-n", help="Candidates per intent / global list."),
) -> None:
    """Build an evidence-first ranked candidate report (deterministic, reproducible)."""
    init_db()
    console.rule("[bold]Candidate report[/bold] — evidence-first ranking")
    report = build_candidate_report(
        intents_path=Path(intents) if intents else None,
        top_n=top_n,
    )

    console.print(
        f"[dim]Corpus: {report.corpus.get('documents', 0):,} docs, "
        f"{report.corpus.get('trials', 0)} trials, "
        f"{len(report.global_top)} global candidates[/dim]"
    )
    console.print()

    table = Table(title="Global top candidates")
    table.add_column("#", style="cyan")
    table.add_column("Name")
    table.add_column("Strength")
    table.add_column("Score", justify="right")
    table.add_column("Stage")
    for cand in report.global_top:
        table.add_row(
            str(cand.rank),
            cand.name,
            cand.evidence_strength,
            str(cand.score.total),
            cand.clinical_stage or "—",
        )
    console.print(table)

    if json_out:
        json_path = Path(json_out)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(json.dumps(report_to_dict(report), indent=2) + "\n")
        console.print(f"\n[green]Wrote[/green] {json_path}")

    if markdown_out:
        md_path = Path(markdown_out)
        md_path.parent.mkdir(parents=True, exist_ok=True)
        md_path.write_text(render_candidate_report_markdown(report))
        console.print(f"[green]Wrote[/green] {md_path}")

    if not json_out and not markdown_out:
        console.print(
            "\n[dim]Tip: pass --json exports/candidate-report.json "
            "--markdown exports/candidate-report.md[/dim]"
        )


@report_app.command("cited-trials")
def report_cited_trials_cmd(
    json_out: str | None = typer.Option(None, "--json", help="Write the leads as JSON."),
    show: int = typer.Option(8, "--show", "-n", help="Example leads to print per registry."),
) -> None:
    """Trials the literature names that no registry we read will give us.

    CTRI, ChiCTR and IRCT publish no API, and WHO's ICTRP search refuses
    programmatic access, so no ingest can go looking for trials from India,
    China and Iran. Papers that report them print their registration number,
    which this recovers along with the paper and the sentence around it.
    These are leads; `ingest ictrp-ids --cited` resolves them into records.
    """
    from dataclasses import asdict

    from vitiligo.reports.cited_trials import by_registry, scan, split_by_confidence

    init_db()
    with session_scope() as session:
        documents = list(session.exec(select(Document)).all())
        known = [t.source_id for t in session.exec(select(Trial)).all()]
    leads = scan(documents, known)
    grouped = by_registry(leads)

    console.rule("[bold]Trials named in papers, missing from our registries[/bold]")
    table = Table()
    table.add_column("Registry", style="cyan")
    table.add_column("Leads", justify="right")
    table.add_column("Example")
    for registry, items in grouped.items():
        table.add_row(registry, str(len(items)), items[0].identifier)
    console.print(table)
    solid, check = split_by_confidence(leads)
    console.print(
        f"[dim]{len(leads)} leads from {len(documents):,} documents. "
        f"{len(solid)} are cited by a paper whose title names the disease; "
        f"{len(check)} {'needs' if len(check) == 1 else 'need'} checking before use.[/dim]\n"
    )
    if check:
        console.print("[yellow]Needs checking[/yellow] — the paper covers more than vitiligo:")
        for lead in check:
            console.print(f"  [cyan]{lead.identifier}[/cyan]  {lead.paper_title[:68]}")
        console.print()

    for registry, items in grouped.items():
        console.print(f"[bold]{registry}[/bold]")
        for lead in items[:show]:
            console.print(f"  [cyan]{lead.identifier}[/cyan]  {lead.paper_title[:68]}")
            console.print(f"    [dim]{lead.cited_by}[/dim]")
        if len(items) > show:
            console.print(f"  [dim]… and {len(items) - show} more[/dim]")
        console.print()
    console.print(
        "[dim]A lead is a trial we know exists, not evidence. Read the registry entry "
        "before counting it.[/dim]"
    )

    if json_out:
        path = Path(json_out)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps([asdict(lead) for lead in leads], indent=2) + "\n")
        console.print(f"[green]Wrote[/green] {path}")


@report_app.command("funding")
def report_funding_cmd(
    since: int = typer.Option(2024, "--since", help="Earliest fiscal year to count."),
    term: str = typer.Option("vitiligo", "--term", help="Topic the project must be about."),
    top_n: int = typer.Option(12, "--top-n", "-n", help="Investigators to show."),
    json_out: str | None = typer.Option(None, "--json", help="Write the summary as JSON."),
) -> None:
    """Who holds NIH funding on the topic now (needs: vitiligo ingest reporter).

    A grant is a plan, not a result. This answers "who is working on this
    today", which is what the roadmap's reviewer and clinical-lead gates need.
    """
    from dataclasses import asdict

    from sqlmodel import select

    from vitiligo.reports.funding import active_investigators, topic_counts
    from vitiligo.storage import ResearchProject

    init_db()
    with session_scope() as session:
        projects = list(session.exec(select(ResearchProject)).all())
    if not projects:
        console.print("[yellow]No funded projects stored.[/yellow] Run: vitiligo ingest reporter")
        raise typer.Exit(code=1)

    people = active_investigators(projects, since_fiscal_year=since, term=term, limit=top_n)
    console.rule(f"[bold]NIH funding[/bold] — {term}, FY{since} onward")
    table = Table()
    table.add_column("Investigator", style="cyan")
    table.add_column("Organization")
    table.add_column("ST")
    table.add_column("Awards", justify="right")
    table.add_column("Total", justify="right")
    table.add_column("Active")
    for person in people:
        table.add_row(
            person.name,
            (person.organization or "")[:34],
            person.state or "",
            str(person.awards),
            f"${person.total_award:,}",
            "yes" if person.has_active_award else "",
        )
    console.print(table)

    counts = topic_counts(
        projects,
        ["resident memory", "IL-15", "JAK", "melanocyte stem", "hair follicle", "relapse"],
        since_fiscal_year=since,
    )
    console.print(
        "[dim]Projects mentioning: " + ", ".join(f"{k} {v}" for k, v in counts.items()) + "[/dim]"
    )
    console.print("[dim]A grant is work being attempted, never evidence that it works.[/dim]")

    if json_out:
        path = Path(json_out)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            json.dumps(
                {
                    "since": since,
                    "term": term,
                    "investigators": [asdict(p) for p in people],
                    "topic_counts": counts,
                },
                indent=2,
            )
            + "\n"
        )
        console.print(f"[green]Wrote[/green] {path}")


@report_app.command("jak")
def report_jak_cmd(
    json_out: str | None = typer.Option(
        None,
        "--json",
        help="Write the full atlas as JSON (e.g. exports/jak-atlas.json).",
    ),
    markdown_out: str | None = typer.Option(
        None,
        "--markdown",
        help="Write a human-readable Markdown atlas (e.g. exports/jak-atlas.md).",
    ),
    csv_dir: str | None = typer.Option(
        None,
        "--csv-dir",
        help="Write trials.csv, outcomes.csv, adverse_events.csv into this directory.",
    ),
) -> None:
    """Build the open JAK-inhibitor evidence atlas (registry data, no LLM)."""
    init_db()
    console.rule("[bold]JAK inhibitor atlas[/bold] — registry evidence for vitiligo")
    atlas = build_jak_atlas()

    studies = len({t.study_id for t in atlas.trials})
    console.print(
        f"[dim]{studies} studies ({len(atlas.trials)} registry records) across "
        f"{sum(1 for a in atlas.agents if a.studies)} agents[/dim]"
    )
    console.print()

    table = Table(title="JAK-family agents in vitiligo")
    table.add_column("Agent")
    table.add_column("OT stage")
    table.add_column("Top trial phase")
    table.add_column("Studies", justify="right")
    table.add_column("Posted results", justify="right")
    table.add_column("Routes")
    for summary in atlas.agents:
        table.add_row(
            summary.name,
            summary.prior_stage or "—",
            summary.max_trial_stage or "—",
            str(summary.studies),
            str(summary.studies_with_posted_results),
            ", ".join(summary.routes) or "—",
        )
    console.print(table)

    if json_out:
        json_path = Path(json_out)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(json.dumps(atlas_to_dict(atlas), indent=2) + "\n")
        console.print(f"\n[green]Wrote[/green] {json_path}")

    if markdown_out:
        md_path = Path(markdown_out)
        md_path.parent.mkdir(parents=True, exist_ok=True)
        md_path.write_text(render_jak_atlas_markdown(atlas))
        console.print(f"[green]Wrote[/green] {md_path}")

    if csv_dir:
        for path in write_jak_atlas_csv(atlas, Path(csv_dir)):
            console.print(f"[green]Wrote[/green] {path}")

    if not (json_out or markdown_out or csv_dir):
        console.print(
            "\n[dim]Tip: pass --json exports/jak-atlas.json --markdown exports/jak-atlas.md "
            "--csv-dir exports/jak-atlas[/dim]"
        )


@report_app.command("jak-arms")
def report_jak_arms_cmd(
    csv_out: str = typer.Option(
        "exports/jak-arms.csv", "--csv", help="Harmonized arm-level table (CSV)."
    ),
    json_out: str | None = typer.Option(None, "--json", help="Also write rows + summary as JSON."),
    with_papers: bool = typer.Option(
        False,
        "--with-papers",
        help=f"Append curated paper rows the registry lacks ({PAPER_CURATION}), flagged by source "
        "and analysis population.",
    ),
) -> None:
    """Build the harmonized arm x endpoint x week table from posted JAK trial results."""
    init_db()
    console.rule("[bold]JAK arm table[/bold] — harmonized responder endpoints")
    rows = harmonize_arms(build_jak_atlas())
    if with_papers:
        from vitiligo.reports.paper_results import (
            cross_check,
            load_curation,
            new_rows,
            to_arm_rows,
        )

        paper = to_arm_rows(load_curation(PAPER_CURATION))
        for check in cross_check(paper, rows):
            colour = "green" if check["agree"] else "red"
            console.print(
                f"[{colour}]paper {check['paper']} vs registry {check['registry']}[/{colour}] "
                f"{check['row']}"
            )
        added = new_rows(paper, rows)
        rows = rows + added
        console.print(f"Added {len(added)} paper rows (of {len(paper)} curated).")
    summary = summarize_arms(rows)
    console.print(
        f"{summary['rows']} rows from {summary['trials']} trials / {summary['arms']} arms; "
        f"[cyan]{summary['model_ready_rows']}[/cyan] model-ready rows "
        f"from {summary['model_ready_trials']} trials"
    )
    for key in ("by_agent", "by_endpoint", "by_week", "flags"):
        console.print(f"[bold]{key}:[/bold] {summary[key]}")

    write_arms_csv(rows, Path(csv_out))
    console.print(f"\n[green]Wrote[/green] {csv_out}")
    if json_out:
        json_path = Path(json_out)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {"summary": summary, "rows": [asdict(r) for r in rows]}
        json_path.write_text(json.dumps(payload, indent=2) + "\n")
        console.print(f"[green]Wrote[/green] {json_path}")


@report_app.command("baseline-severity")
def report_baseline_severity_cmd(
    csv_out: str = typer.Option(
        "exports/baseline-severity.csv",
        "--csv",
        help="Arm-level baseline severity table (CSV).",
    ),
    json_out: str | None = typer.Option(None, "--json", help="Also write rows + summary as JSON."),
    include_total: bool = typer.Option(
        False, "--include-total", help="Include trial-level Total summary rows."
    ),
) -> None:
    """Extract arm-level baseline VASI and BSA severity from posted CT.gov results."""
    from vitiligo.reports.baseline_severity import (
        extract_baseline_severity,
        summarize_baseline_severity,
        write_baseline_severity_csv,
    )

    init_db()
    console.rule("[bold]Baseline severity[/bold] — CT.gov arm-level VASI / BSA")
    records = extract_baseline_severity(include_total=include_total)
    summary = summarize_baseline_severity(records)
    console.print(
        f"[cyan]{summary['records']}[/cyan] arm-metric rows across "
        f"[cyan]{len(summary['trials'])}[/cyan] vitiligo trials: {', '.join(summary['trials'])}"
    )
    for metric, info in summary["by_metric"].items():
        console.print(
            f"  [bold]{metric}[/bold]: {info['arms']} arms across {len(info['trials'])} trials "
            f"(range {info['min']:.3g}-{info['max']:.3g}; sources={info['sources']})"
        )
    write_baseline_severity_csv(records, Path(csv_out))
    console.print(f"\n[green]Wrote[/green] {csv_out}")
    if json_out:
        json_path = Path(json_out)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {"summary": summary, "rows": [asdict(r) for r in records]}
        json_path.write_text(json.dumps(payload, indent=2) + "\n")
        console.print(f"[green]Wrote[/green] {json_path}")


@report_app.command("validations")
def report_validations_cmd(
    json_out: str | None = typer.Option(None, "--json", help="Write full validation ledger JSON."),
) -> None:
    """Verify all SHA-256 pre-registration seals, mechanisms, and translational audits."""
    from vitiligo.reports.validation_ledger import build_validation_ledger

    ledger = build_validation_ledger()
    seals = ledger["seals"]
    mechs = ledger["mechanisms"]
    audits = ledger["biomarker_and_perturbation_audits"]
    console.rule("[bold]Validation ledger[/bold] — SHA-256 seals, mechanisms & audits")
    console.print(
        f"SHA-256 seals: [cyan]{seals['verified']}/{seals['total']}[/cyan] verified · "
        f"Mechanisms: [cyan]{mechs['total']}[/cyan] · "
        f"Omics/proteomics audits: [cyan]{len(audits)}[/cyan]"
    )
    table = Table(title="Pre-registered Biomarker & Perturbation Audits")
    table.add_column("Domain", style="bold")
    table.add_column("Pre-Reg ID")
    table.add_column("Verdict")
    for audit in audits:
        table.add_row(str(audit["domain"]), str(audit["id"]), str(audit["verdict"]))
    console.print(table)
    if json_out:
        out_path = Path(json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(ledger, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        console.print(f"[green]Wrote[/green] {out_path}")
    if not seals["all_verified"]:
        raise typer.Exit(code=1)


@report_app.command("synthesis")
def report_synthesis_cmd(
    json_out: str | None = typer.Option(None, "--json", help="Write cross-seal synthesis JSON."),
    md_out: str | None = typer.Option(
        None, "--markdown", help="Write cross-seal synthesis Markdown report."
    ),
) -> None:
    """Compile the deterministic 57-GEO cross-seal translational synthesis."""
    from vitiligo.reports.cross_seal_synthesis import (
        build_cross_seal_synthesis,
        render_cross_seal_markdown,
    )

    syn = build_cross_seal_synthesis()
    seals = syn["preregistration_seals"]
    cc = syn["corpus_completion"]
    va = syn["verdict_accounting"]
    console.rule("[bold]Cross-seal synthesis[/bold] — 57-GEO corpus & S1PR1/McSC ledger")
    console.print(
        f"Seals: [cyan]{seals['verified']}/{seals['total']}[/cyan] · "
        f"Audited viable GEOs: [cyan]{cc['n_total_audited_viable_geos']}[/cyan] "
        f"(+{cc['n_excluded_or_wrapper_geos']} excluded/wrappers = "
        f"[cyan]{cc['n_total_corpus_geos_accounted']}[/cyan]) · "
        f"Species: [cyan]{', '.join(cc['mammalian_species'])}[/cyan] · "
        f"Verdicts: [cyan]{va['total_mechanical_verdicts_across_12_seals']}[/cyan]"
    )
    if json_out:
        out_path = Path(json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(syn, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        console.print(f"[green]Wrote[/green] {out_path}")
    if md_out:
        out_md = Path(md_out)
        out_md.parent.mkdir(parents=True, exist_ok=True)
        out_md.write_text(render_cross_seal_markdown(syn), encoding="utf-8")
        console.print(f"[green]Wrote[/green] {out_md}")
    if not seals["all_verified"]:
        raise typer.Exit(code=1)


@report_app.command("target-matrix")
def report_target_matrix_cmd(
    json_out: str | None = typer.Option(None, "--json", help="Write 6-layer target matrix JSON."),
    md_out: str | None = typer.Option(
        None, "--markdown", help="Write 6-layer target matrix Markdown report."
    ),
) -> None:
    """Compile the deterministic 6-layer translational target evidence convergence matrix."""
    from vitiligo.reports.target_convergence import (
        load_or_build_target_convergence_matrix,
        render_target_convergence_markdown,
    )

    matrix = load_or_build_target_convergence_matrix()
    s = matrix["summary"]
    seals = matrix["preregistration_seals"]
    console.rule("[bold]Translational target convergence matrix[/bold] — 33 targets x 6 layers")
    console.print(
        f"Seals: [cyan]{seals['verified']}/{seals['total']}[/cyan] · "
        f"Targets: [cyan]{s['n_targets']}[/cyan] ({s['n_axes']} axes) · "
        f"Validated: [cyan]{s['n_clinically_validated']}[/cyan] · "
        f"Phase 2: [cyan]{s['n_clinical_repurposing']}[/cyan] · "
        f"White space: [yellow]{s['n_white_space_targets']}[/yellow] "
        f"([yellow]{s['n_zero_kg_drug_white_space']} zero-KG-drug[/yellow]) · "
        f"3-species: [cyan]{s['n_three_species_conserved']}[/cyan]"
    )
    if json_out:
        out_path = Path(json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(matrix, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        console.print(f"[green]Wrote[/green] {out_path}")
    if md_out:
        out_md = Path(md_out)
        out_md.parent.mkdir(parents=True, exist_ok=True)
        out_md.write_text(render_target_convergence_markdown(matrix), encoding="utf-8")
        console.print(f"[green]Wrote[/green] {out_md}")
    if not seals["all_ok"]:
        raise typer.Exit(code=1)


def _paper_tables(pmcids: list[str]) -> dict[str, Any]:
    from vitiligo.reports.paper_results import parse_tables
    from vitiligo.sources.pmc import PMCClient

    with PMCClient() as client:
        return {p: parse_tables(client.fetch_article_xml(p)) for p in pmcids}


@papers_app.command("tables")
def papers_tables_cmd(pmcid: str = typer.Argument(..., help="e.g. PMC11169949")) -> None:
    """Print an open-access article's tables as parsed (for curation)."""
    for table in _paper_tables([pmcid])[pmcid]:
        console.rule(f"{table.label}  {table.caption[:100]}")
        for cells in table.rows:
            console.print(" | ".join(cells), markup=False, highlight=False)
        if table.footnote:
            console.print(f"[dim]{table.footnote}[/dim]")


@papers_app.command("verify")
def papers_verify_cmd(
    path: str = typer.Option(str(PAPER_CURATION), "--file", help="Curation file."),
) -> None:
    """Check every curated number against the printed table cell in the article."""
    from vitiligo.reports.paper_results import load_curation, verify

    results = load_curation(Path(path))
    tables = _paper_tables(sorted({r.pmcid for r in results}))
    problems = verify(results, tables)
    for problem in problems:
        console.print(f"[red]{problem}[/red]")
    console.print(
        f"{len(results) - len(problems)} of {len(results)} curated numbers match their cells."
    )
    if problems:
        raise typer.Exit(code=1)


def _geo_accessions(accessions: list[str] | None) -> list[str]:
    """Explicit accessions, or every GEO series in the corpus."""
    if accessions:
        return accessions
    init_db()
    with session_scope() as session:
        rows = session.exec(
            select(Document.source_id)
            .where(Document.source == SourceKind.GEO)
            .order_by(Document.source_id)
        ).all()
    return [str(r) for r in rows]


@geo_data_app.command("list")
def geo_data_list_cmd(
    accessions: list[str] | None = typer.Argument(  # noqa: B008 (variadic arguments are lists)
        None, help="GSE accessions (default: every GEO series in the corpus)."
    ),
) -> None:
    """Show what each series offers for download, without fetching anything."""
    from vitiligo.sources.geo_files import list_files

    table = Table(title="GEO supplementary files")
    table.add_column("Series", style="cyan")
    table.add_column("Files", justify="right")
    table.add_column("Listed size", justify="right")
    table.add_column("Largest file")
    total = 0
    with httpx.Client(timeout=httpx.Timeout(60.0, connect=15.0), follow_redirects=True) as client:
        for accession in _geo_accessions(accessions):
            files = list_files(accession, client)
            size = sum(f.listed_bytes for f in files)
            total += size
            largest = max(files, key=lambda f: f.listed_bytes).name if files else "—"
            table.add_row(
                accession,
                str(len(files)) if files else "0 (on samples)",
                f"{size / 1e6:.1f} MB",
                largest[:46],
            )
    console.print(table)
    console.print(f"[dim]Listed total: {total / 1e9:.2f} GB (the listing rounds sizes).[/dim]")


@geo_data_app.command("fetch")
def geo_data_fetch_cmd(
    accessions: list[str] | None = typer.Argument(  # noqa: B008 (variadic arguments are lists)
        None, help="GSE accessions (default: every GEO series in the corpus)."
    ),
    cache: str = typer.Option("data/geo", "--cache", help="Where files are stored."),
    max_mb: float | None = typer.Option(
        None, "--max-mb", help="Skip any single file larger than this."
    ),
) -> None:
    """Download series supplementary files, recording URL, size and SHA-256 for each."""
    from vitiligo.sources.geo_files import cache_summary, fetch_series

    cache_dir = Path(cache)
    downloaded = cached = skipped = 0
    new_bytes = 0
    with httpx.Client(timeout=httpx.Timeout(300.0, connect=15.0), follow_redirects=True) as client:
        for remote, result, note in fetch_series(
            _geo_accessions(accessions),
            cache_dir,
            client=client,
            max_bytes=int(max_mb * 1e6) if max_mb else None,
        ):
            if note == "downloaded" and result is not None:
                downloaded += 1
                new_bytes += result.bytes
                console.print(
                    f"[green]↓[/green] {remote.accession}/{remote.name} ({result.megabytes:.1f} MB)"
                )
            elif note == "cached":
                cached += 1
            else:
                skipped += 1
                console.print(f"[yellow]-[/yellow] {remote.accession}/{remote.name}: {note}")

    summary = cache_summary(cache_dir)
    console.print(
        f"\n[bold]{downloaded}[/bold] downloaded ({new_bytes / 1e9:.2f} GB), "
        f"{cached} already cached, {skipped} skipped."
    )
    console.print(
        f"Cache: {summary['files']} files from {summary['series']} series, "
        f"{summary['bytes'] / 1e9:.2f} GB in {cache_dir}/"
    )


@geo_data_app.command("labels")
def geo_data_labels(
    limit: int | None = typer.Option(None, "--limit", "-l", help="Cap series (smoke testing)."),
    refresh: bool = typer.Option(False, "--refresh", help="Re-read series already labelled."),
) -> None:
    """Read each series' per-sample labels from its GEO series matrix.

    The series metadata says a dataset exists and how many samples it has.
    This says what each sample is — lesional, non-lesional, healthy, treated,
    repigmented — which is the difference between a dataset we can cite and
    one we can analyse.
    """
    import httpx

    from vitiligo.sources.geo_matrix import (
        USER_AGENT,
        fetch_samples,
        is_about_vitiligo,
    )

    init_db()
    with session_scope() as session:
        series = list(session.exec(select(Document).where(Document.source == SourceKind.GEO)))
    console.rule("[bold]GEO per-sample labels[/bold]")
    console.print(f"Series: [cyan]{len(series)}[/cyan]\n")

    labelled = relevant = samples_total = no_matrix = 0
    table = Table()
    table.add_column("Series", style="cyan")
    table.add_column("Samples", justify="right")
    table.add_column("Vitiligo")
    table.add_column("Labels")

    with httpx.Client(
        timeout=180.0, follow_redirects=True, headers={"User-Agent": USER_AGENT}
    ) as client:
        for document in series[: limit or len(series)]:
            metadata = dict(document.raw_metadata or {})
            if metadata.get("sample_labels") and not refresh:
                continue
            samples = fetch_samples(document.source_id, client)
            if not samples:
                no_matrix += 1
                continue
            about = is_about_vitiligo(samples, title=document.title)
            labelled += 1
            relevant += int(about)
            samples_total += len(samples)
            metadata["sample_labels"] = [
                {
                    "accession": s.accession,
                    "title": s.title,
                    "source_name": s.source_name,
                    "organism": s.organism,
                    "characteristics": s.characteristics,
                }
                for s in samples
            ]
            metadata["vitiligo_relevant"] = about
            with session_scope() as session:
                stored = session.get(Document, document.id)
                if stored is not None:
                    stored.raw_metadata = metadata
            vocabulary = sorted({s.source_name for s in samples if s.source_name})
            table.add_row(
                document.source_id,
                str(len(samples)),
                "[green]yes[/green]" if about else "[yellow]no[/yellow]",
                ", ".join(vocabulary)[:52] or "—",
            )

    console.print(table)
    console.print(
        f"\n[bold]{labelled}[/bold] series labelled, [bold]{samples_total}[/bold] samples. "
        f"{relevant} are about vitiligo; {labelled - relevant} matched the search on something "
        f"else. {no_matrix} series have no matrix file."
    )


@geo_data_app.command("expression")
def geo_data_expression_cmd(
    cache: str = typer.Option("data/geo", "--cache", help="Where files are stored."),
) -> None:
    """Which genes vitiligo skin expresses differently, comparison by comparison.

    Fetches each series matrix and platform annotation it lacks, tests every
    comparison the series' labels define, and writes the genes that pass for
    ``vitiligo graph seed-evidence`` to load. Needs the ``expression`` extra.
    """
    from pathlib import Path

    from vitiligo.models.expression import CONTRASTS, compare, load, write_results
    from vitiligo.sources.geo_expression import fetch_inputs

    root = Path(cache)
    arrays = [c for c in CONTRASTS if c.platform]
    fetch_inputs(
        sorted({c.series for c in arrays}), sorted({str(c.platform) for c in arrays}), root
    )
    results = [compare(c, load(c, root)) for c in CONTRASTS]

    table = Table()
    table.add_column("Series", style="cyan")
    table.add_column("Comparison")
    table.add_column("n", justify="right")
    table.add_column("Genes", justify="right")
    table.add_column("Higher", justify="right")
    table.add_column("Lower", justify="right")
    table.add_column("Sees melanocyte loss")
    for r in results:
        passing = r.passing()
        table.add_row(
            r.contrast.series,
            r.contrast.label,
            f"{r.n_case} v {r.n_control}",
            f"{len(r.genes):,}",
            str(sum(r.log2fc[i] > 0 for i in passing)),
            str(sum(r.log2fc[i] < 0 for i in passing)),
            "[green]yes[/green]" if r.sees_melanocyte_loss else "[red]no: not used[/red]",
        )
    console.print(table)
    path = write_results(results, root)
    console.print(f"Written to {path}. Load with: vitiligo graph seed-evidence")


@geo_data_app.command("status")
def geo_data_status_cmd(
    cache: str = typer.Option("data/geo", "--cache", help="Where files are stored."),
) -> None:
    """What the local cache holds."""
    from vitiligo.sources.geo_files import cache_summary

    summary = cache_summary(Path(cache))
    if not summary["files"]:
        console.print(f"[yellow]Nothing cached in {cache}/[/yellow] — run: vitiligo geo-data fetch")
        return
    table = Table(title=f"GEO data cache ({cache}/)")
    table.add_column("Series", style="cyan")
    table.add_column("Files", justify="right")
    table.add_column("Size", justify="right")
    for accession, entry in summary["by_series"].items():
        table.add_row(accession, str(entry["files"]), f"{entry['bytes'] / 1e6:.1f} MB")
    console.print(table)
    console.print(
        f"[dim]{summary['files']} files, {summary['bytes'] / 1e9:.2f} GB. "
        f"Provenance in {cache}/manifest.json[/dim]"
    )


def _load_mechanisms(path: str) -> list[Any]:
    from vitiligo.mechanisms import load

    try:
        return load(Path(path))
    except FileNotFoundError as exc:
        console.print(f"[red]No curation file at {path}[/red]")
        raise typer.Exit(code=2) from exc


@mechanism_app.command("list")
def mechanism_list_cmd(
    path: str = typer.Option(str(MECHANISM_CURATION), "--file", help="Curation file."),
) -> None:
    """List mechanistic hypotheses with what their supporting evidence reaches."""
    from vitiligo.mechanisms import CAUSAL_LABELS, OUTCOMES, assess, corpus_identifiers

    mechanisms = _load_mechanisms(path)
    held = corpus_identifiers()
    readable = {
        "testable_now": "[green]testable now[/green]",
        "blocked_on_new_data": "[yellow]needs new data[/yellow]",
        "missing_dataset": "[yellow]dataset not held[/yellow]",
        "no_data_named": "[dim]no dataset named[/dim]",
    }
    table = Table(title="Mechanistic hypotheses")
    table.add_column("ID", style="cyan", overflow="fold")
    table.add_column("Outcome")
    table.add_column("Status")
    table.add_column("Supporting evidence reaches")
    table.add_column("For / against", justify="right")
    table.add_column("Can we test it?")
    for m in mechanisms:
        feasibility = assess(m, held)
        table.add_row(
            m.id,
            f"{m.outcome}. {OUTCOMES.get(m.outcome, '?')}",
            m.status,
            CAUSAL_LABELS.get(m.causal_support, m.causal_support),
            f"{len(m.supporting())} / {len(m.against())}",
            readable.get(feasibility.status, feasibility.status),
        )
    console.print(table)
    console.print(
        "[dim]Supporting evidence reaches: the strongest rung any supporting source "
        "reaches on the causal ladder. It is computed, not curated.[/dim]"
    )


@mechanism_app.command("show")
def mechanism_show_cmd(
    mechanism_id: str = typer.Argument(..., help="e.g. trm-il15-relapse"),
    path: str = typer.Option(str(MECHANISM_CURATION), "--file", help="Curation file."),
    json_out: bool = typer.Option(False, "--json", help="Print the record as JSON."),
) -> None:
    """Print one hypothesis: the chain, its evidence, the rivals, and the test."""
    from vitiligo.mechanisms import CAUSAL_LABELS, OUTCOMES, to_dict

    mechanisms = _load_mechanisms(path)
    found = next((m for m in mechanisms if m.id == mechanism_id), None)
    if found is None:
        console.print(f"[red]No hypothesis {mechanism_id!r}[/red] in {path}")
        raise typer.Exit(code=1)
    if json_out:
        console.print_json(json.dumps(to_dict(found), default=str))
        return

    console.rule(f"[bold]{found.title}[/bold]")
    console.print(
        f"[dim]{found.id} · {found.status} · outcome {found.outcome}: "
        f"{OUTCOMES.get(found.outcome, '?')} · reviewed {found.last_reviewed}[/dim]\n"
    )
    chain = Table(show_header=False, box=None, pad_edge=False)
    chain.add_column("Level", style="cyan", no_wrap=True)
    chain.add_column("Statement")
    for label, value in (
        ("Biological state", found.biological_state),
        ("Mechanistic hypothesis", found.mechanistic_claim),
        ("Intervention hypothesis", found.intervention),
        ("Experimental outcome", found.experimental_outcome),
        ("Clinical outcome", found.clinical_outcome),
    ):
        chain.add_row(label, value)
    console.print(chain)
    console.print(
        f"\n[bold]Context[/bold]: {found.context.subtype} · {found.context.tissue} · "
        f"{found.context.cell_type} · {found.context.disease_stage}"
    )
    console.print(
        f"[bold]Supporting evidence reaches[/bold]: "
        f"{CAUSAL_LABELS.get(found.causal_support, found.causal_support)}\n"
    )

    evidence = Table(title="Evidence")
    evidence.add_column("Stance")
    evidence.add_column("Causal level")
    evidence.add_column("Source", style="cyan")
    evidence.add_column("What it shows")
    for e in found.evidence:
        evidence.add_row(
            e.stance, CAUSAL_LABELS.get(e.causal_level, e.causal_level), e.ref, e.shows
        )
    console.print(evidence)

    console.print("\n[bold]Competing explanations[/bold]")
    for c in found.competing:
        console.print(f"- {c.explanation}")
        console.print(f"  [dim]Told apart by: {c.distinguished_by}[/dim]")

    console.print("\n[bold]Test[/bold]")
    for label, value in (
        ("Question", found.test.question),
        ("Data", found.test.data),
        ("If correct", found.test.if_correct),
        ("If incorrect", found.test.if_incorrect),
        ("Decides", found.test.decides),
    ):
        console.print(f"- [cyan]{label}[/cyan]: {value}")
    console.print(f"\n[bold]Uncertainty[/bold]: {found.uncertainty}")

    from vitiligo.mechanisms import assess, corpus_identifiers

    feasibility = assess(found, corpus_identifiers())
    console.print(f"\n[bold]Can we test it?[/bold] {feasibility.status.replace('_', ' ')}")
    if feasibility.held:
        console.print(f"  datasets held: {', '.join(feasibility.held)}")
    if feasibility.missing:
        console.print(f"  [yellow]not in the corpus:[/yellow] {', '.join(feasibility.missing)}")
    if feasibility.note:
        console.print(f"  [dim]{feasibility.note}[/dim]")
    if found.seal:
        console.print(
            f"[dim]Sealed {found.seal.get('sealed_at')} · {found.seal.get('sha256')}[/dim]"
        )


@mechanism_app.command("verify")
def mechanism_verify_cmd(
    path: str = typer.Option(str(MECHANISM_CURATION), "--file", help="Curation file."),
    structure_only: bool = typer.Option(
        False, "--structure-only", help="Skip the corpus checks (no local corpus needed)."
    ),
) -> None:
    """Check the chain, falsifiability, citations, causal levels and seals."""
    from vitiligo.mechanisms import check_structure, verify

    mechanisms = _load_mechanisms(path)
    if structure_only:
        problems = check_structure(mechanisms)
    else:
        init_db()
        problems = verify(mechanisms)
    for problem in problems:
        console.print(f"[red]{problem}[/red]")
    checked = "structure" if structure_only else "structure, citations and seals"
    console.print(
        f"{len(mechanisms) - len({p.split(':')[0] for p in problems})} of {len(mechanisms)} "
        f"hypotheses pass ({checked})."
    )
    if problems:
        raise typer.Exit(code=1)


@mechanism_app.command("seal")
def mechanism_seal_cmd(
    mechanism_id: str = typer.Argument(..., help="Hypothesis to seal."),
    path: str = typer.Option(str(MECHANISM_CURATION), "--file", help="Curation file."),
) -> None:
    """Freeze a hypothesis's claim, context and test with a SHA-256 (evidence stays open)."""
    from datetime import UTC, datetime

    from vitiligo.mechanisms import from_dict, seal_hash, verify

    raw = json.loads(Path(path).read_text())
    record = next((r for r in raw["mechanisms"] if r.get("id") == mechanism_id), None)
    if record is None:
        console.print(f"[red]No hypothesis {mechanism_id!r}[/red] in {path}")
        raise typer.Exit(code=1)
    if record.get("seal"):
        console.print(f"[yellow]{mechanism_id} is already sealed[/yellow]; edit the seal by hand.")
        raise typer.Exit(code=1)

    init_db()
    mechanism = from_dict(record)
    problems = verify([mechanism])
    if problems:
        for problem in problems:
            console.print(f"[red]{problem}[/red]")
        console.print("[red]Not sealed: fix the problems above first.[/red]")
        raise typer.Exit(code=1)

    sealed_at = datetime.now(UTC).isoformat()
    record["seal"] = {"sha256": seal_hash(mechanism), "sealed_at": sealed_at}
    record["status"] = "sealed"
    Path(path).write_text(json.dumps(raw, indent=1, ensure_ascii=False) + "\n")
    console.print(f"[green]Sealed[/green] {mechanism_id}: {record['seal']['sha256']}")
    console.print(
        "[dim]The seal covers the claim, context and test; evidence may still grow.[/dim]"
    )


def _backtest_summary(path: Path) -> dict[str, Any]:
    """Overall metrics of a back-test file, plus its SHA-256, for sealing into a forecast."""
    raw = path.read_bytes()
    data = json.loads(raw)
    loto = data["leave_one_trial_out"]
    timing = data["time_extrapolation"]
    loto_points = [p for fold in loto["folds"].values() for p in fold["points"]]

    def signed_error(points: list[dict[str, Any]]) -> float | None:
        """Mean of (predicted median - observed), percentage points; > 0 = over-prediction."""
        if not points:
            return None
        diffs = [float(p["predicted"]["median"]) - float(p["observed"]) for p in points]
        return round(100 * sum(diffs) / len(diffs), 2)

    return {
        "file": str(path),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "leave_one_trial_out": loto["overall"],
        "leave_one_trial_out_mean_signed_error_pp": signed_error(loto_points),
        "leave_one_trial_out_all_converged": loto.get("all_folds_converged"),
        "time_extrapolation": timing["overall"],
        "time_extrapolation_mean_signed_error_pp": signed_error(timing["points"]),
        "time_extrapolation_converged": timing.get("converged"),
    }


def _model_inputs() -> tuple[list[ArmEndpointRow], dict[str, str]]:
    """Arm table rows plus each agent's route from the atlas (all registries)."""
    init_db()
    atlas = build_jak_atlas()
    routes = {s.name: s.routes[0] for s in atlas.agents if len(s.routes) == 1}
    return harmonize_arms(atlas), routes


def _committed_code_or_exit() -> dict[str, str]:
    """The commit to seal into a forecast; exits if the model code is uncommitted."""
    from vitiligo.discovery.forecasts import committed_code

    try:
        return committed_code()
    except RuntimeError as exc:
        console.print(f"[red]{exc}[/red]")
        raise typer.Exit(code=2) from exc


TOPLINE_CURATION = Path("curation/topline-results.json")


def model_inputs_v03(
    *, with_toplines: bool, with_papers: bool = True
) -> tuple[list[ArmEndpointRow], dict[str, str], dict[str, bool]]:
    """v0.3 inputs: registry rows + curated paper rows the registry lacks (+ toplines),
    agent routes, and which trials are phase 3 (from the registry record)."""
    from vitiligo.reports.paper_results import load_curation, load_toplines, new_rows, to_arm_rows

    init_db()
    atlas = build_jak_atlas()
    routes = {s.name: s.routes[0] for s in atlas.agents if len(s.routes) == 1}
    rows = harmonize_arms(atlas)
    if with_papers:
        rows = rows + new_rows(to_arm_rows(load_curation(PAPER_CURATION)), rows)
    phase3 = {t.source_id: "PHASE3" in (t.phases or []) for t in atlas.trials}
    if with_toplines:
        toplines = load_toplines(TOPLINE_CURATION)
        rows = rows + toplines
        phase3 |= {r.source_id: True for r in toplines}  # all toplines are phase 3
    return rows, routes, phase3


@model_app.command("backtest")
def model_backtest_cmd(
    instrument: str = typer.Option("F-VASI", "--instrument", help="F-VASI or T-VASI."),
    out: str | None = typer.Option(None, "--out", help="Write full back-test results as JSON."),
) -> None:
    """Leave-one-trial-out and week-24 -> later-weeks back-tests of the scenario model."""
    from vitiligo.models.jak_mbma import backtest_leave_one_trial_out, backtest_time_extrapolation

    rows, routes = _model_inputs()
    console.rule(f"[bold]Scenario model back-tests[/bold] — {instrument}")
    loto = backtest_leave_one_trial_out(rows, instrument, agent_routes=routes)
    console.print(f"[bold]Leave-one-trial-out[/bold] ({loto['design']}): {loto['overall']}")
    for trial, fold in loto["folds"].items():
        status = "converged" if fold["converged"] else "[red]NOT converged[/red]"
        console.print(f"  {trial}: {fold['metrics']}  {status}")
    time_bt = backtest_time_extrapolation(rows, instrument, agent_routes=routes)
    console.print(f"[bold]Time extrapolation[/bold] ({time_bt['design']}): {time_bt['overall']}")
    if out:
        path = Path(out)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            json.dumps({"leave_one_trial_out": loto, "time_extrapolation": time_bt}, indent=2)
            + "\n"
        )
        console.print(f"[green]Wrote[/green] {path}")


@model_app.command("predict")
def model_predict_cmd(
    agent: str = typer.Option(
        ..., "--agent", help="e.g. ritlecitinib (unseen agents use the class prior)."
    ),
    dose: float = typer.Option(
        ..., "--dose", help="Dose per administration (mg, or % for creams)."
    ),
    unit: str = typer.Option("mg", "--unit", help="mg or %."),
    frequency: str = typer.Option("QD", "--frequency", help="QD or BID."),
    week: int = typer.Option(24, "--week"),
    threshold: int = typer.Option(75, "--threshold", help="VASI improvement threshold (25-100)."),
    instrument: str = typer.Option("F-VASI", "--instrument", help="F-VASI or T-VASI."),
    loading_dose: bool = typer.Option(
        False, "--loading-dose", help="Regimen starts with a loading dose."
    ),
    route: str | None = typer.Option(
        None, "--route", help="oral or topical (only used for agents without data)."
    ),
    phototherapy: bool = typer.Option(False, "--phototherapy", help="Combined with phototherapy."),
    n_active: int | None = typer.Option(None, "--n-active", help="Trial size: active arm."),
    n_control: int | None = typer.Option(None, "--n-control", help="Trial size: control arm."),
    label: str | None = typer.Option(None, "--label", help="Name for a frozen forecast."),
    freeze: str | None = typer.Option(
        None, "--freeze", help="Write a timestamped, SHA-256-sealed forecast JSON to this path."
    ),
    backtest: str | None = typer.Option(
        None,
        "--backtest",
        help="Back-test JSON (from `model backtest`) whose summary is sealed into the forecast.",
    ),
    public_check: str | None = typer.Option(
        None,
        "--public-results-check",
        help="Where you searched for already-public results (sponsor press releases, conference abstracts, publications) and what you found; sealed into the record."
        + " Required with --freeze.",
    ),
) -> None:
    """Predict a scenario's responder rate vs placebo in a new trial, with uncertainty."""
    if freeze and not (public_check or "").strip():
        console.print(
            "[red]--freeze needs --public-results-check: registry status alone misses "
            "toplines announced in press releases or at conferences.[/red]"
        )
        raise typer.Exit(code=2)
    code = _committed_code_or_exit() if freeze else None
    from vitiligo.models.jak_mbma import (
        PRIORS,
        Scenario,
        build_dataset,
        converged,
        fit,
        predict,
    )
    from vitiligo.models.jak_mbma import freeze as freeze_record

    rows, routes = _model_inputs()
    data = build_dataset(rows, instrument, agent_routes=routes)
    posterior = fit(data)
    if not converged(posterior):
        console.print(
            f"[red]Model did not converge: {posterior.diagnostics}. No prediction made.[/red]"
        )
        raise typer.Exit(code=1)
    scenario = Scenario(
        agent=agent,
        dose=dose,
        dose_unit=unit,
        frequency=frequency,
        week=week,
        threshold=threshold,
        loading_dose=loading_dose,
        phototherapy=phototherapy,
        route=route,
    )
    result = predict(posterior, scenario, n_active=n_active, n_control=n_control)

    def pct(interval: dict[str, float]) -> str:
        return (
            f"{100 * interval['median']:.1f}% (80%: {100 * interval['lo80']:.1f}-"
            f"{100 * interval['hi80']:.1f}; 95%: {100 * interval['lo95']:.1f}-{100 * interval['hi95']:.1f})"
        )

    endpoint = f"{instrument}{threshold} at week {week}"
    console.rule(f"[bold]Scenario[/bold] — {agent} {dose:g}{unit} {frequency}, {endpoint}")
    console.print(f"Active:     {pct(result['p_active'])}")
    console.print(f"Placebo:    {pct(result['p_control'])}")
    console.print(f"Difference: {pct(result['difference'])}")
    console.print(f"P(active > placebo): {result['p_active_beats_control']:.3f}")
    for note in result["extrapolation"]:
        console.print(f"[yellow]Extrapolation:[/yellow] {note}")
    console.print(f"[dim]Model diagnostics: {posterior.diagnostics}[/dim]")

    if freeze:
        observations = [asdict(o) for o in data.observations]
        record = freeze_record(
            {
                "label": label or f"{agent} {endpoint}",
                "engine_version": __version__,
                "model": "jak_mbma ordered-probit v0.2",
                "priors": PRIORS,
                "dataset": data.summary(),
                "data_sha256": hashlib.sha256(
                    json.dumps(observations, sort_keys=True).encode()
                ).hexdigest(),
                "diagnostics": posterior.diagnostics,
                "backtest_at_freeze": _backtest_summary(Path(backtest)) if backtest else None,
                "prediction": result,
                "public_results_check": public_check,
                "code": code,
                "disclaimer": "Research forecast; not medical advice or a treatment recommendation.",
            }
        )
        path = Path(freeze)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(record, indent=2, default=str) + "\n")
        console.print(f"[green]Frozen[/green] {path}  sha256={record['sha256']}")


def _ledger() -> Any:
    from vitiligo.discovery.ledger import Ledger

    return Ledger(get_settings().resolved_ledger_path)


@discover_app.command("run")
def discover_run_cmd(
    alpha: float = typer.Option(0.10, "--alpha", help="Target false discovery rate (e-LOND)."),
    belief: float = typer.Option(
        0.80, "--belief", help="Only test claims the held-out model believes at least this much."
    ),
    max_trials: int | None = typer.Option(
        None, "--max-trials", help="Rounds (held-out trials) to run."
    ),
    seed: int = typer.Option(20261014, "--seed"),
) -> None:
    """Run discovery rounds over held-out trials with unspent evidence (needs '[model]')."""
    from vitiligo.discovery.loop import LoopConfig, run_discovery

    rows, routes = _model_inputs()
    ledger = _ledger()
    console.rule(f"[bold]Discovery loop[/bold] — ledger {ledger.path}")
    logs = run_discovery(
        rows,
        ledger,
        LoopConfig(alpha=alpha, belief_threshold=belief, seed=seed),
        agent_routes=routes,
        max_trials=max_trials,
    )
    if not logs:
        console.print("No unspent evidence units left — new data is needed for more tests.")
    for log in logs:
        console.print(
            f"\n[bold]Round {log.trial}[/bold]: {len(log.tests)} tests, {log.abstained} abstained"
            + (
                f" ({', '.join(f'{n} {r}' for r, n in sorted(log.abstain_reasons.items()))})"
                if log.abstain_reasons
                else ""
            )
        )
        for note in log.notes:
            console.print(f"  [yellow]{note}[/yellow]")
        for test in log.tests:
            colour = {"discovery": "green", "evidence": "cyan"}.get(test["status"], "dim")
            console.print(
                f"  t={test['t']:<3} [{colour}]{test['status']:<13}[/{colour}] "
                f"log10 e={test['log10_e']:>7} (needs {test['threshold_log10_e']}) "
                f"belief={test['belief']}  {test['statement']}"
            )
    console.print(f"\n[bold]Ledger:[/bold] {ledger.summary()}")


@discover_app.command("ledger")
def discover_ledger_cmd() -> None:
    """Show the ledger: tests, discoveries, policy statistics, pending forecasts."""
    ledger = _ledger()
    summary = ledger.summary()
    console.rule(f"[bold]Discovery ledger[/bold] — {ledger.path}")
    console.print(summary)
    table = Table(title="Tests (global order)")
    for column in ("t", "status", "log10 e", "belief", "statement"):
        table.add_column(column)
    for row in ledger.tested():
        table.add_row(
            str(row["t"]),
            row["status"],
            f"{row['log_e'] / 2.302585092994046:.2f}",
            f"{row['belief']:.2f}" if row["belief"] is not None else "-",
            row["statement"],
        )
    console.print(table)


@discover_app.command("import-forecasts")
def discover_import_cmd(
    directory: str = typer.Argument(..., help="Folder with sealed forecast JSON files."),
) -> None:
    """Add sealed forecasts to the ledger as pending tier-2 hypotheses (seals verified)."""
    ledger = _ledger()
    for path in sorted(Path(directory).glob("*.json")):
        record = json.loads(path.read_text())
        if "sha256" not in record or "prediction" not in record:
            continue  # e.g. back-test files stored alongside the forecasts
        added = ledger.import_forecast(record, str(path))
        console.print(f"{'[green]imported[/green]' if added else 'already present'}: {path.name}")


@discover_app.command("forecast-pending")
def discover_forecast_pending_cmd(
    out: str = typer.Option(
        ..., "--out", help="Folder for sealed forecasts (commit it to timestamp them)."
    ),
    backtest_dir: str | None = typer.Option(
        None, "--backtest-dir", help="Folder with backtest-*-<INSTRUMENT>.json to seal alongside."
    ),
    public_check: str = typer.Option(
        ...,
        "--public-results-check",
        help="Where you searched for already-public results (sponsor press releases, conference abstracts, publications) and what you found; sealed into the record.",
    ),
    skip_trials: list[str] | None = typer.Option(  # noqa: B008 (repeatable options are lists)
        None, "--skip", help="Trial id to leave out, e.g. results already public (repeatable)."
    ),
) -> None:
    """Seal forecasts for every unreported JAK trial the registry describes well enough."""
    if not public_check.strip():
        console.print("[red]--public-results-check must say what was searched and found.[/red]")
        raise typer.Exit(code=2)
    code = _committed_code_or_exit()
    from vitiligo.discovery.forecasts import forecast_target, registry_targets, write_forecast
    from vitiligo.models.jak_mbma import PRIORS, build_dataset, converged, fit

    init_db()
    atlas = build_jak_atlas()
    routes = {s.name: s.routes[0] for s in atlas.agents if len(s.routes) == 1}
    rows = harmonize_arms(atlas)
    ledger = _ledger()
    already = " ".join(ledger.forecast_labels())
    protocols = []
    with session_scope() as session:
        for jt in atlas.trials:
            if jt.outcomes or jt.source != "ctgov" or jt.source_id in already:
                continue
            if jt.source_id in (skip_trials or []):
                console.print(f"[dim]skip {jt.source_id}: --skip[/dim]")
                continue
            trial = session.exec(select(Trial).where(Trial.source_id == jt.source_id)).first()
            study = (trial.raw_metadata or {}).get("study") if trial else None
            if study:
                protocols.append(
                    (jt.source_id, jt.status or "", study.get("protocolSection") or {})
                )
    targets, skips = registry_targets(protocols)
    console.rule(f"[bold]Forecasting unreported trials[/bold] — {len(targets)} targets")
    for skip in skips:
        console.print(f"[dim]skip {skip.trial}: {skip.reason}[/dim]")

    posteriors: dict[str, Any] = {}
    for instrument in sorted({t.instrument for t in targets}):
        data = build_dataset(rows, instrument, agent_routes=routes)
        posterior = fit(data)
        if not converged(posterior):
            console.print(
                f"[red]{instrument}: fit did not converge {posterior.diagnostics}; skipped[/red]"
            )
            continue
        observations = [asdict(o) for o in data.observations]
        posteriors[instrument] = (
            posterior,
            data,
            hashlib.sha256(json.dumps(observations, sort_keys=True).encode()).hexdigest(),
        )

    directory = Path(out)
    for target in targets:
        if target.instrument not in posteriors:
            continue
        posterior, data, data_sha = posteriors[target.instrument]
        summary, p_active, p_control = forecast_target(posterior, target, routes=routes)
        backtest = None
        if backtest_dir:
            candidates = sorted(Path(backtest_dir).glob(f"backtest-*-{target.instrument}.json"))
            backtest = _backtest_summary(candidates[-1]) if candidates else None
        path, record = write_forecast(
            target,
            summary,
            p_active,
            p_control,
            directory,
            context={
                "engine_version": __version__,
                "model": "jak_mbma ordered-probit v0.2",
                "priors": PRIORS,
                "dataset": data.summary(),
                "data_sha256": data_sha,
                "diagnostics": posterior.diagnostics,
                "backtest_at_freeze": backtest,
                "public_results_check": public_check,
                "code": code,
                "disclaimer": "Research forecast; not medical advice. No results for this trial were consulted.",
            },
        )
        ledger.import_forecast(record, str(path))
        a, c = summary["p_active"], summary["p_control"]
        console.print(
            f"[green]sealed[/green] {target.key}: active {100 * a['median']:.1f}% "
            f"(80%: {100 * a['lo80']:.1f}-{100 * a['hi80']:.1f}) vs control {100 * c['median']:.1f}%; "
            f"P(beats)={summary['p_active_beats_control']:.2f}"
        )


def _model_name(record: dict[str, Any]) -> str:
    """Short model name of a sealed forecast. The first manual records (Tranquillo,
    2026-10-14) carry a stale "v0" label but were made with v0.2."""
    name = str(record.get("model", "?")).removeprefix("jak_mbma ordered-probit ")
    return "v0.2" if name == "v0" else name.removesuffix(" (challenger)")


@discover_app.command("check-forecasts")
def discover_check_forecasts_cmd(
    paths: list[str] | None = typer.Argument(  # noqa: B008 (variadic arguments are lists)
        None, help="Forecast files or folders (default: forecasts/)."
    ),
    json_out: str | None = typer.Option(None, "--json", help="Write all results as JSON."),
    markdown_out: str | None = typer.Option(
        None, "--markdown", help="Append a Markdown table (e.g. $GITHUB_STEP_SUMMARY)."
    ),
) -> None:
    """Score sealed forecasts against ClinicalTrials.gov posted results (no corpus needed)."""
    from vitiligo.discovery.forecasts import check_forecasts
    from vitiligo.sources.ctgov import CTGovClient

    with CTGovClient() as client:
        results = check_forecasts([Path(p) for p in (paths or ["forecasts"])], client.fetch_study)

    def cell(detail: dict[str, Any], key: str) -> str:
        value = detail.get(key)
        return (
            "-"
            if value is None
            else ("yes" if value is True else "no" if value is False else f"{value:.2f}")
        )

    lines = [
        "| Forecast | Model | Status | Observed active / control | In 80% | Direction | Log score |",
        "|---|---|---|---|---|---|---|",
    ]
    for path, r in results:
        model = _model_name(json.loads(path.read_text()))
        obs = r.detail.get("observed")
        observed = f"{obs['rate_active']:.1%} / {obs['rate_control']:.1%}" if obs else "-"
        status = "scored" if r.resolved else r.detail.get("reason", "pending")
        lines.append(
            f"| {r.label} | {model} | {status} | {observed} | {cell(r.detail, 'active_in80')} "
            f"| {cell(r.detail, 'direction_correct')} | {cell(r.detail, 'log_score')} |"
        )
    scored = sum(r.resolved for _p, r in results)
    lines.append("")
    lines.append(f"{scored} of {len(results)} sealed forecasts have posted results.")
    from vitiligo.discovery.forecasts import PREREGISTERED_COMPARISON, compare_models

    records = [(p, json.loads(p.read_text())) for p, _r in results]
    scored_by_model = [
        (_model_name(rec), rec, r) for (_p, rec), (_p2, r) in zip(records, results, strict=True)
    ]
    for title, keep in (
        ("Pre-registered comparison (decides the default)", PREREGISTERED_COMPARISON.__contains__),
        ("Other targets (reported, not decisive)", lambda k: k not in PREREGISTERED_COMPARISON),
    ):
        for pair, summary in compare_models(scored_by_model, keys=keep).items():
            if summary["targets"]:
                scores = ", ".join(f"{k} {v:.2f}" for k, v in summary.items() if k != "targets")
                lines.append(
                    f"{title}, {pair}: {summary['targets']} common resolved targets; "
                    f"log score {scores}"
                )
    console.print("\n".join(lines))
    if json_out:
        payload = [{"file": str(p), **asdict(r)} for p, r in results]
        Path(json_out).write_text(json.dumps(payload, indent=2, default=str) + "\n")
    if markdown_out:
        with open(markdown_out, "a") as fh:
            fh.write("## Sealed forecasts vs posted results\n\n" + "\n".join(lines) + "\n")


@discover_app.command("watch")
def discover_watch_cmd(
    paths: list[str] | None = typer.Argument(  # noqa: B008 (variadic arguments are lists)
        None, help="Sealed forecast files or folders (default: forecasts/)."
    ),
    days: int = typer.Option(8, "--days", help="Look back this many days."),
    since: str | None = typer.Option(
        None, "--since", help="Look back to this date (YYYY-MM-DD); overrides --days."
    ),
    json_out: str | None = typer.Option(None, "--json", help="Write the report as JSON."),
    markdown_out: str | None = typer.Option(
        None, "--markdown", help="Append the report as Markdown (e.g. $GITHUB_STEP_SUMMARY)."
    ),
) -> None:
    """Rank pending results by what they would tell us, and list what is new.

    New: Europe PMC papers and preprints, JAK vitiligo trials registered or updated
    on ClinicalTrials.gov, NCBI GEO expression series, and SEC filings mentioning vitiligo (needs SEC_USER_AGENT).
    """
    from datetime import date, timedelta

    import httpx

    from vitiligo.discovery import watch
    from vitiligo.discovery.forecasts import check_forecasts
    from vitiligo.sources.ctgov import CTGovClient

    start = date.fromisoformat(since) if since else date.today() - timedelta(days=days)
    studies: dict[str, Any] = {}
    with CTGovClient() as client:

        def fetch(nct_id: str) -> dict[str, Any] | None:
            study: dict[str, Any] | None = client.fetch_study(nct_id)
            studies[nct_id] = study
            return study

        results = check_forecasts([Path(p) for p in (paths or ["forecasts"])], fetch)
    sealed = []
    for path, result in results:
        record = json.loads(path.read_text())
        sealed.append((_model_name(record), path, record, result))
    ranked = watch.rank_pending(sealed, studies)

    lines = [
        "## What pending results would tell us",
        "",
        "Mutual information between each result and which sealed model is right "
        "(maximum: log of the number of models).",
        "",
        "| Target | Models | Arm sizes | Information (nats) | P(true model gets 75%) |",
        "|---|---|---|---|---|",
    ]
    for t in ranked:
        trial, instrument, threshold, week, dose = t.key
        lines.append(
            f"| {trial} {instrument}{threshold} wk {week}, dose {dose:g} | {', '.join(t.models)} "
            f"| {t.n_active} / {t.n_control} ({t.sizes_from}) "
            f"| {t.mutual_information_nats:.2f} of {t.max_nats:.2f} | {t.p_true_model_gets_75pct:.2f} |"
        )
    if not ranked:
        lines.append("| none pending | | | | |")

    pending_trials = {t.key[0] for t in ranked}
    evidence_ranking = watch.ranked_trials(Path("forecasts/voi/ranking"))
    durability = watch.durability_trials(Path("forecasts/durability"))
    sources: list[tuple[str, Any]] = [
        ("Europe PMC", lambda: watch.europe_pmc(start)),
        ("ClinicalTrials.gov", lambda: watch.ctgov(start)),
        ("NCBI GEO", lambda: watch.geo(start)),
        ("SEC filings", lambda: watch.sec_filings(start, get_settings().sec_user_agent)),
    ]
    report: dict[str, Any] = {"since": start.isoformat(), "ranked": [asdict(t) for t in ranked]}
    lines += ["", f"## New since {start.isoformat()}", ""]
    for name, run in sources:
        try:
            hits = run()
        except (httpx.HTTPError, ValueError) as exc:
            lines += [f"**{name}:** unavailable ({type(exc).__name__}).", ""]
            report[name] = {"error": str(exc)}
            continue
        if hits is None:
            lines += [f"**{name}:** skipped; set SEC_USER_AGENT to a contact name and email.", ""]
            report[name] = {"skipped": "SEC_USER_AGENT not set"}
            continue
        report[name] = [asdict(h) for h in hits]
        if not hits:
            lines += [f"**{name}:** nothing new.", ""]
            continue
        lines += [
            f"**{name}** ({len(hits)})",
            "",
            "| Date | Item | Agents | Note |",
            "|---|---|---|---|",
        ]
        for h in sorted(hits, key=lambda h: h.date, reverse=True):
            note = h.note
            if any(trial in h.title for trial in pending_trials):
                note = f"{note}; **sealed forecast pending**".lstrip("; ")
            if any(trial in h.title for trial in evidence_ranking):
                note = f"{note}; **in the evidence ranking**".lstrip("; ")
            if any(trial in h.title for trial in durability):
                note = f"{note}; **durability forecast pending**".lstrip("; ")
            title = h.title.replace("|", "/")
            lines.append(
                f"| {h.date} | [{title}]({h.url}) | {', '.join(h.agents) or '-'} | {note} |"
            )
        lines.append("")
    lines.append("Every item is a lead to read, not a curated result.")
    console.print("\n".join(lines))
    if json_out:
        Path(json_out).write_text(json.dumps(report, indent=2, default=str) + "\n")
    if markdown_out:
        with open(markdown_out, "a") as fh:
            fh.write("\n".join(lines) + "\n")


@discover_app.command("resolve")
def discover_resolve_cmd() -> None:
    """Score pending forecasts whose results are now posted (run after a corpus refresh)."""
    from vitiligo.discovery.forecasts import resolve

    init_db()
    rows = harmonize_arms(build_jak_atlas())
    for result in resolve(_ledger(), rows):
        status = "[green]resolved[/green]" if result.resolved else "[dim]pending[/dim]"
        console.print(f"{status} {result.label}: {result.detail}")


@app.command("serve")
def serve_cmd(
    host: str = typer.Option(None, "--host", help="Override bind host."),
    port: int = typer.Option(None, "--port", help="Override bind port."),
    reload: bool = typer.Option(False, "--reload", help="Auto-reload on code changes (dev only)."),
) -> None:
    """Run the Evidence Engine web UI."""
    settings = get_settings()
    bind_host = host or settings.effective_web_host
    bind_port = port or settings.effective_web_port

    import uvicorn

    console.rule("[bold]Vitiligo Initiative — Evidence Engine[/bold]")
    console.print(f"Serving on [cyan]http://{bind_host}:{bind_port}[/cyan]")
    console.print("[dim]Serves stored records only; no model is called.[/dim]")

    uvicorn.run(
        "vitiligo.web.app:app",
        host=bind_host,
        port=bind_port,
        reload=reload,
        log_level=settings.log_level.lower(),
    )


if __name__ == "__main__":
    app()
