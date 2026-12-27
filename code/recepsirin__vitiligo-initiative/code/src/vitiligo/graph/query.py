"""Query helpers for the vitiligo knowledge graph."""

from __future__ import annotations

import re
from dataclasses import dataclass

from sqlalchemy import case, desc, func, or_
from sqlmodel import Session, col, select

from vitiligo.graph.normalize import normalize_entity_key
from vitiligo.storage import get_engine
from vitiligo.storage.models import GraphEdge, GraphEntity


@dataclass(frozen=True)
class GraphStatsRow:
    label: str
    count: int


@dataclass(frozen=True)
class GraphEdgeView:
    id: int
    subject_kind: str
    subject_name: str
    subject_key: str
    predicate: str
    object_kind: str
    object_name: str
    object_key: str
    confidence: float
    extraction_method: str
    evidence_count: int
    # Whether the relation was measured or is a source's assertion, and for a
    # measured one, how directly it speaks to cause.
    claim: str = "asserted"
    causal_level: str | None = None


def summarize_graph() -> dict[str, list[GraphStatsRow]]:
    with Session(get_engine(), expire_on_commit=False) as session:
        entities = int(session.exec(select(func.count()).select_from(GraphEntity)).one() or 0)
        edges = int(session.exec(select(func.count()).select_from(GraphEdge)).one() or 0)
        kind_rows = session.exec(
            select(GraphEntity.kind, func.count())
            .group_by(GraphEntity.kind)
            .order_by(desc(func.count()))
        ).all()
        predicate_rows = session.exec(
            select(GraphEdge.predicate, func.count())
            .group_by(GraphEdge.predicate)
            .order_by(desc(func.count()))
        ).all()
        method_rows = session.exec(
            select(GraphEdge.extraction_method, func.count())
            .group_by(GraphEdge.extraction_method)
            .order_by(desc(func.count()))
        ).all()
        claim_rows = session.exec(
            select(GraphEdge.claim, func.count())
            .group_by(GraphEdge.claim)
            .order_by(desc(func.count()))
        ).all()
        causal_rows = session.exec(
            select(GraphEdge.causal_level, func.count())
            .where(GraphEdge.causal_level.is_not(None))  # type: ignore[union-attr]
            .group_by(GraphEdge.causal_level)
            .order_by(desc(func.count()))
        ).all()

    return {
        "total": [
            GraphStatsRow(label="entities", count=entities),
            GraphStatsRow(label="edges", count=edges),
        ],
        "by_kind": [
            GraphStatsRow(
                label=str(kind.value if hasattr(kind, "value") else kind), count=int(count)
            )
            for kind, count in kind_rows
        ],
        "by_predicate": [
            GraphStatsRow(
                label=str(pred.value if hasattr(pred, "value") else pred),
                count=int(count),
            )
            for pred, count in predicate_rows
        ],
        "by_method": [
            GraphStatsRow(label=str(method or "unknown"), count=int(count))
            for method, count in method_rows
        ],
        "by_claim": [
            GraphStatsRow(
                label=str(claim.value if hasattr(claim, "value") else claim), count=int(count)
            )
            for claim, count in claim_rows
        ],
        "by_causal_level": [
            GraphStatsRow(label=str(level), count=int(count)) for level, count in causal_rows
        ],
    }


def search_entities(query: str, *, limit: int = 25) -> list[GraphEntity]:
    """Entities whose key is the query's, first, then those whose name holds it.

    Sorted by name alone, "vitiligo" returned 25 other entities before the disease.
    """
    needle = query.strip()
    if not needle:
        return []
    key = normalize_entity_key(needle)
    pattern = f"%{needle.lower()}%"
    with Session(get_engine(), expire_on_commit=False) as session:
        stmt = (
            select(GraphEntity)
            .where(
                or_(
                    col(GraphEntity.key) == key,
                    col(GraphEntity.name).ilike(pattern),
                )
            )
            .order_by(case((col(GraphEntity.key) == key, 0), else_=1), GraphEntity.name)
            .limit(limit)
        )
        return list(session.exec(stmt).all())


def get_neighbors(
    name_or_key: str,
    *,
    hops: int = 1,
    limit: int = 50,
) -> list[GraphEdgeView]:
    hops = max(1, min(hops, 2))
    key = normalize_entity_key(name_or_key)
    with Session(get_engine(), expire_on_commit=False) as session:
        entity = session.exec(
            select(GraphEntity).where(
                or_(col(GraphEntity.key) == key, col(GraphEntity.name).ilike(name_or_key))
            )
        ).first()
        if entity is None or entity.id is None:
            return []

        frontier = {entity.id}
        seen_edges: set[int] = set()
        views: list[GraphEdgeView] = []

        for _ in range(hops):
            if not frontier:
                break
            stmt = (
                select(GraphEdge)
                .where(
                    or_(
                        col(GraphEdge.subject_id).in_(frontier),
                        col(GraphEdge.object_id).in_(frontier),
                    )
                )
                .order_by(desc(col(GraphEdge.confidence)))
                .limit(limit * 2)
            )
            batch = list(session.exec(stmt).all())
            next_frontier: set[int] = set()
            for edge in batch:
                if edge.id in seen_edges:
                    continue
                seen_edges.add(edge.id)  # type: ignore[arg-type]
                view = _edge_to_view(session, edge)
                if view:
                    views.append(view)
                next_frontier.add(edge.subject_id)
                next_frontier.add(edge.object_id)
            frontier = next_frontier - {entity.id}

        views.sort(key=lambda v: v.confidence, reverse=True)
        return views[:limit]


def _edge_to_view(session: Session, edge: GraphEdge) -> GraphEdgeView | None:
    if edge.id is None:
        return None
    subject = session.get(GraphEntity, edge.subject_id)
    obj = session.get(GraphEntity, edge.object_id)
    if subject is None or obj is None:
        return None
    pred = edge.predicate.value if hasattr(edge.predicate, "value") else str(edge.predicate)
    subj_kind = subject.kind.value if hasattr(subject.kind, "value") else str(subject.kind)
    obj_kind = obj.kind.value if hasattr(obj.kind, "value") else str(obj.kind)
    return GraphEdgeView(
        id=edge.id,
        subject_kind=subj_kind,
        subject_name=subject.name,
        subject_key=subject.key,
        predicate=pred,
        object_kind=obj_kind,
        object_name=obj.name,
        object_key=obj.key,
        confidence=edge.confidence,
        extraction_method=edge.extraction_method,
        evidence_count=len(edge.evidence or []),
        claim=edge.claim.value if hasattr(edge.claim, "value") else str(edge.claim),
        causal_level=edge.causal_level,
    )


def _intent_tokens(intent: str) -> set[str]:
    return {t for t in re.findall(r"[a-z0-9]{3,}", intent.lower()) if t not in _STOPWORDS}


_STOPWORDS = frozenset(
    {
        "the",
        "and",
        "for",
        "with",
        "vitiligo",
        "stop",
        "drive",
        "active",
        "non",
        "segmental",
        "repigmentation",
    }
)
