"""Offline standalone HTML dual-annotator & adjudication workbench for the N=400 relation audit.

Generates a single self-contained, strictly blinded HTML5 application
(``docs/relations/annotator-workbench.html``) directly from
``docs/relations/extractor-validation-blind-sheet.csv`` with ZERO external
network assets and ZERO withheld key metadata.

Features:
- Strictly blinded embedding of the 9 public CSV columns only.
- Fast keyboard-driven annotation (``1``-``4`` labels, ``q``-``y`` error codes,
  ``ArrowLeft``/``ArrowRight`` navigation, ``u`` next unlabeled, ``f`` flag,
  ``n`` notes, ``?`` rubric drawer).
- Automatic non-leaking client-side highlighting of ``subject_name`` and
  ``object_name`` inside each quoted snippet, plus verified clickable source
  URLs (PubMed, DOI, ClinicalTrials.gov, CTIS/EUCTR, WHO ICTRP, NIH RePORTER).
- Isolated per-annotator ``localStorage`` autosave, CSV resume import, and
  12-column RFC-4180 CSV export strictly compatible with
  ``scripts/review/run_extractor_validation_audit.py score``.
- Built-in **Adjudicate A vs B** mode: load ``annotator_a.csv`` and
  ``annotator_b.csv`` locally in the browser, inspect live pre-adjudication
  Cohen's kappa (4-way & binary), resolve disagreements side-by-side, and
  export ``adjudicated.csv``.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from urllib.parse import quote

BLIND_PUBLIC_COLUMNS: tuple[str, ...] = (
    "item_id",
    "subject_name",
    "subject_kind",
    "predicate",
    "object_name",
    "object_kind",
    "section",
    "source_id",
    "snippet",
)

FORBIDDEN_KEY_COLUMNS: frozenset[str] = frozenset(
    {
        "model_score",
        "score_bin",
        "confidence_tier",
        "section_tier",
        "raw_biored_relation",
        "corroborated_curated",
        "corroborated_pubtator3",
        "corroborated_any_independent",
        "curated_polarity_conflict",
        "linguistic_flags",
        "edge_id",
    }
)


def resolve_source_url(source_id: str) -> tuple[str, str]:
    """Map a blinded ``source_id`` to a clickable reference URL and concise button label."""
    sid = source_id.strip()
    if ":" not in sid:
        return ("", sid)
    prefix, raw_val = sid.split(":", 1)
    pref = prefix.strip().lower()
    val = raw_val.strip()
    if pref == "pmid":
        return (f"https://pubmed.ncbi.nlm.nih.gov/{quote(val, safe='')}/", f"PubMed {val}")
    if pref == "doi":
        return (f"https://doi.org/{quote(val, safe='/._-()')}", f"DOI {val}")
    if pref == "ctgov":
        return (f"https://clinicaltrials.gov/study/{quote(val, safe='')}", f"CT.gov {val}")
    if pref == "euctr":
        return (
            f"https://euclinicaltrials.eu/search-for-clinical-trials/?lang=en&EUCT={quote(val, safe='')}",
            f"EU CTIS {val}",
        )
    if pref == "ictrp":
        return (
            f"https://trialsearch.who.int/Trial2.aspx?TrialID={quote(val, safe='')}",
            f"WHO ICTRP {val}",
        )
    if pref == "reporter":
        return (
            f"https://reporter.nih.gov/quickSearch/{quote(val, safe='')}",
            f"NIH RePORTER {val}",
        )
    return ("", sid)


def load_blinded_items(blind_csv_path: Path) -> list[dict[str, str]]:
    """Load strictly blinded rows from the 400-relation CSV and assert zero withheld fields."""
    with blind_csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = set(reader.fieldnames or [])
        leaked = fieldnames & FORBIDDEN_KEY_COLUMNS
        if leaked:
            raise ValueError(f"Blinded CSV contains withheld key columns: {sorted(leaked)}")
        missing = [c for c in BLIND_PUBLIC_COLUMNS if c not in fieldnames]
        if missing:
            raise ValueError(f"Blinded CSV missing required columns: {missing}")

        items: list[dict[str, str]] = []
        for row in reader:
            item = {col: (row.get(col) or "").strip() for col in BLIND_PUBLIC_COLUMNS}
            url, label = resolve_source_url(item["source_id"])
            item["source_url"] = url
            item["source_label"] = label
            items.append(item)
    return items


def _safe_inline_json(obj: object) -> str:
    """Serialize JSON safely for embedding inside an HTML ``<script>`` tag."""
    return (
        json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
        .replace("</", "<\\/")
        .replace("<!--", "<\\!--")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def build_annotator_workbench_html(
    blind_csv_path: Path,
    out_html_path: Path | None = None,
) -> str:
    """Build the self-contained offline HTML dual-annotator and adjudication workbench."""
    items = load_blinded_items(blind_csv_path)
    items_json = _safe_inline_json(items)
    html_text = _HTML_TEMPLATE.replace("__BLIND_ITEMS_JSON__", items_json).replace(
        "__TOTAL_ITEMS__", str(len(items))
    )
    if out_html_path is not None:
        out_html_path.parent.mkdir(parents=True, exist_ok=True)
        out_html_path.write_text(html_text, encoding="utf-8")
    return html_text


_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Vitiligo KG Relation Extractor — Blinded N=__TOTAL_ITEMS__ Dual-Annotator Workbench</title>
<style>
  :root {
    --bg: #f8fafc;
    --surface: #ffffff;
    --surface-2: #f1f5f9;
    --border: #cbd5e1;
    --border-soft: #e2e8f0;
    --text: #0f172a;
    --text-muted: #475569;
    --text-soft: #64748b;
    --accent: #1d4ed8;
    --accent-soft: #dbeafe;
    --ok: #059669;
    --ok-soft: #d1fae5;
    --warn: #d97706;
    --warn-soft: #fef3c7;
    --err: #dc2626;
    --err-soft: #fee2e2;
    --purple: #6d28d9;
    --purple-soft: #ede9fe;
    --radius: 10px;
    --font: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
  }
  * { box-sizing: border-box; }
  html, body {
    margin: 0; padding: 0; height: 100%;
    font-family: var(--font); background: var(--bg); color: var(--text);
    -webkit-font-smoothing: antialiased;
  }
  body { display: flex; flex-direction: column; min-height: 100vh; }

  /* Header */
  header.topbar {
    background: var(--surface); border-bottom: 1px solid var(--border-soft);
    padding: 10px 18px; display: flex; align-items: center; gap: 14px; flex-wrap: wrap;
    position: sticky; top: 0; z-index: 20;
  }
  .brand { display: flex; flex-direction: column; gap: 1px; margin-right: 6px; }
  .brand h1 { margin: 0; font-size: 15px; font-weight: 700; letter-spacing: -0.01em; }
  .brand .sub { font-size: 11px; color: var(--text-soft); }
  .mode-tabs { display: inline-flex; background: var(--surface-2); padding: 3px; border-radius: 8px; gap: 2px; }
  .mode-tab {
    border: 0; background: transparent; padding: 6px 12px; border-radius: 6px;
    font-size: 12.5px; font-weight: 600; color: var(--text-muted); cursor: pointer;
  }
  .mode-tab.active { background: var(--surface); color: var(--text); box-shadow: 0 1px 2px rgba(15,23,42,.08); }
  .topbar-right { margin-left: auto; display: flex; align-items: center; gap: 8px; flex-wrap: wrap; }

  .pill-select, .btn {
    font-family: var(--font); font-size: 12.5px; font-weight: 600;
    border-radius: 7px; border: 1px solid var(--border); background: var(--surface);
    color: var(--text); padding: 6px 11px; cursor: pointer; display: inline-flex;
    align-items: center; gap: 6px; text-decoration: none;
  }
  .btn:hover { background: var(--surface-2); }
  .btn-primary { background: var(--accent); border-color: var(--accent); color: #fff; }
  .btn-primary:hover { background: #1e40af; }
  .btn-ok { background: var(--ok); border-color: var(--ok); color: #fff; }
  .btn-ok:hover { background: #047857; }
  .btn-ghost { border-color: transparent; background: transparent; color: var(--text-muted); }
  .btn-ghost:hover { background: var(--surface-2); color: var(--text); }
  .btn-sm { padding: 4px 9px; font-size: 12px; }
  .kbd {
    font-family: var(--mono); font-size: 10.5px; font-weight: 700;
    background: var(--surface-2); border: 1px solid var(--border);
    border-radius: 4px; padding: 1px 5px; color: var(--text-muted);
  }
  .btn-primary .kbd, .btn-ok .kbd { background: rgba(255,255,255,.18); border-color: rgba(255,255,255,.35); color: #fff; }

  /* Layout */
  .workspace {
    display: grid; grid-template-columns: 290px minmax(0, 1fr);
    gap: 16px; padding: 16px 18px; max-width: 1460px; width: 100%; margin: 0 auto; flex: 1;
  }
  @media (max-width: 960px) { .workspace { grid-template-columns: 1fr; } }

  .panel {
    background: var(--surface); border: 1px solid var(--border-soft);
    border-radius: var(--radius); box-shadow: 0 1px 2px rgba(15,23,42,.03);
  }

  /* Sidebar */
  .sidebar { display: flex; flex-direction: column; overflow: hidden; max-height: calc(100vh - 86px); position: sticky; top: 68px; }
  .side-head { padding: 12px 13px; border-bottom: 1px solid var(--border-soft); }
  .prog-row { display: flex; justify-content: space-between; align-items: baseline; margin-bottom: 6px; }
  .prog-big { font-size: 19px; font-weight: 800; letter-spacing: -0.02em; }
  .prog-meta { font-size: 11.5px; color: var(--text-soft); }
  .prog-track { height: 7px; border-radius: 99px; background: var(--surface-2); overflow: hidden; margin-bottom: 8px; }
  .prog-fill { height: 100%; background: var(--ok); width: 0%; transition: width .2s ease; }
  .pred-bars { display: grid; grid-template-columns: 1fr 1fr; gap: 5px 8px; margin-top: 8px; }
  .pred-mini { font-size: 10.5px; color: var(--text-muted); }
  .pred-mini-top { display: flex; justify-content: space-between; margin-bottom: 2px; font-weight: 600; }
  .pred-mini-bar { height: 4px; background: var(--surface-2); border-radius: 99px; overflow: hidden; }
  .pred-mini-fill { height: 100%; background: var(--accent); }

  .side-filters { padding: 9px 13px; border-bottom: 1px solid var(--border-soft); display: flex; flex-direction: column; gap: 7px; }
  .search-input {
    width: 100%; padding: 6px 9px; border: 1px solid var(--border); border-radius: 6px;
    font-size: 12.5px; font-family: var(--font); background: var(--bg);
  }
  .filter-chips { display: flex; flex-wrap: wrap; gap: 4px; }
  .chip {
    border: 1px solid var(--border-soft); background: var(--surface-2); color: var(--text-muted);
    font-size: 11px; font-weight: 600; border-radius: 99px; padding: 3px 8px; cursor: pointer;
  }
  .chip.active { background: var(--text); color: #fff; border-color: var(--text); }
  .pred-select {
    width: 100%; padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    font-size: 12px; font-family: var(--font); background: var(--surface);
  }

  .item-list { overflow-y: auto; flex: 1; padding: 6px; }
  .list-row {
    width: 100%; text-align: left; border: 1px solid transparent; background: transparent;
    padding: 7px 9px; border-radius: 7px; cursor: pointer; display: flex; align-items: center; gap: 8px;
    font-family: var(--font); color: var(--text); margin-bottom: 2px;
  }
  .list-row:hover { background: var(--surface-2); }
  .list-row.active { background: var(--accent-soft); border-color: #93c5fd; }
  .status-dot { width: 9px; height: 9px; border-radius: 50%; flex-shrink: 0; background: #cbd5e1; }
  .status-dot.CORRECT { background: var(--ok); }
  .status-dot.NEGATED_OR_HEDGED { background: var(--warn); }
  .status-dot.DIRECTION_OR_POLARITY_ERROR { background: var(--purple); }
  .status-dot.FALSE_POSITIVE_UNRELATED { background: var(--err); }
  .status-dot.ISSUE { background: #ef4444; box-shadow: 0 0 0 2px #fecaca; }
  .row-main { min-width: 0; flex: 1; }
  .row-id { font-family: var(--mono); font-size: 11.5px; font-weight: 700; display: flex; align-items: center; gap: 5px; }
  .row-triple { font-size: 11px; color: var(--text-soft); white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  .flag-star { color: var(--warn); font-size: 12px; }

  /* Main review card */
  .main-col { display: flex; flex-direction: column; gap: 14px; min-width: 0; }
  .card { padding: 18px 20px; }
  .card-meta {
    display: flex; align-items: center; justify-content: space-between; gap: 10px; flex-wrap: wrap;
    padding-bottom: 12px; border-bottom: 1px solid var(--border-soft); margin-bottom: 14px;
  }
  .meta-left { display: flex; align-items: center; gap: 8px; flex-wrap: wrap; }
  .item-badge { font-family: var(--mono); font-size: 14px; font-weight: 800; color: var(--text); }
  .sec-badge {
    font-size: 11px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.03em;
    padding: 3px 8px; border-radius: 5px; background: var(--surface-2); color: var(--text-muted);
    border: 1px solid var(--border-soft);
  }
  .sec-badge.primary { background: #ecfdf5; color: #065f46; border-color: #a7f3d0; }
  .src-link {
    font-size: 12px; font-weight: 600; color: var(--accent); text-decoration: none;
    padding: 3px 8px; border-radius: 6px; background: #eff6ff; border: 1px solid #bfdbfe;
  }
  .src-link:hover { background: #dbeafe; }

  /* Visual Triple Banner */
  .triple-banner {
    display: flex; align-items: center; justify-content: center; gap: 10px; flex-wrap: wrap;
    padding: 14px 16px; border-radius: 9px; background: #f8fafc; border: 1px solid var(--border-soft);
    margin-bottom: 16px;
  }
  .ent-box {
    display: inline-flex; align-items: center; gap: 7px; padding: 7px 12px;
    border-radius: 8px; font-size: 15px; font-weight: 700; border: 1.5px solid;
  }
  .ent-sub { background: #eff6ff; border-color: #93c5fd; color: #1e3a8a; }
  .ent-obj { background: #f5f3ff; border-color: #c4b5fd; color: #4c1d95; }
  .ent-kind {
    font-size: 9.5px; font-weight: 800; text-transform: uppercase; letter-spacing: 0.04em;
    padding: 2px 5px; border-radius: 4px; background: rgba(255,255,255,.8); color: var(--text-muted);
  }
  .pred-pill {
    font-family: var(--mono); font-size: 13px; font-weight: 800; letter-spacing: 0.02em;
    padding: 6px 12px; border-radius: 99px; color: #fff; display: inline-flex; align-items: center; gap: 5px;
  }
  .pred-TREATS { background: #059669; }
  .pred-CAUSES { background: #dc2626; }
  .pred-INHIBITS { background: #d97706; }
  .pred-ACTIVATES { background: #2563eb; }
  .pred-TARGETS { background: #7c3aed; }
  .pred-ASSOCIATED_WITH { background: #475569; }

  /* Snippet Box */
  .snippet-wrap {
    padding: 16px 18px; border-radius: 9px; background: #ffffff;
    border: 1px solid var(--border); border-left: 4px solid var(--accent);
    margin-bottom: 16px;
  }
  .snippet-label {
    font-size: 10.5px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.06em;
    color: var(--text-soft); margin-bottom: 7px; display: flex; justify-content: space-between;
  }
  .snippet-text { font-size: 16.5px; line-height: 1.65; color: #0f172a; margin: 0; }
  mark.hl-sub { background: #dbeafe; color: #1e3a8a; padding: 1px 4px; border-radius: 4px; font-weight: 700; }
  mark.hl-obj { background: #ede9fe; color: #4c1d95; padding: 1px 4px; border-radius: 4px; font-weight: 700; }
  mark.hl-both { background: #fef08a; color: #713f12; padding: 1px 4px; border-radius: 4px; font-weight: 700; }

  /* Choice grids */
  .section-lbl {
    font-size: 11.5px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.05em;
    color: var(--text-muted); margin: 0 0 8px 0; display: flex; align-items: center; justify-content: space-between;
  }
  .label-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 9px; margin-bottom: 15px; }
  @media (max-width: 680px) { .label-grid { grid-template-columns: 1fr; } }
  .choice-btn {
    text-align: left; padding: 11px 13px; border-radius: 8px; border: 1.5px solid var(--border);
    background: var(--surface); cursor: pointer; transition: all .12s ease;
    display: flex; flex-direction: column; gap: 3px; font-family: var(--font);
  }
  .choice-btn:hover { border-color: #94a3b8; background: #f8fafc; }
  .choice-top { display: flex; align-items: center; gap: 8px; font-size: 13px; font-weight: 800; color: var(--text); }
  .choice-desc { font-size: 11.5px; color: var(--text-muted); line-height: 1.35; }
  .choice-btn.sel-CORRECT { border-color: var(--ok); background: #ecfdf5; box-shadow: 0 0 0 2px rgba(5,150,105,.18); }
  .choice-btn.sel-NEGATED_OR_HEDGED { border-color: var(--warn); background: #fffbeb; box-shadow: 0 0 0 2px rgba(217,119,6,.18); }
  .choice-btn.sel-DIRECTION_OR_POLARITY_ERROR { border-color: var(--purple); background: #f5f3ff; box-shadow: 0 0 0 2px rgba(109,40,217,.18); }
  .choice-btn.sel-FALSE_POSITIVE_UNRELATED { border-color: var(--err); background: #fef2f2; box-shadow: 0 0 0 2px rgba(220,38,38,.18); }

  .error-box {
    padding: 12px 14px; border-radius: 8px; border: 1px solid var(--border-soft);
    background: var(--bg); margin-bottom: 14px; transition: opacity .15s ease;
  }
  .error-box.disabled { opacity: 0.45; }
  .error-box.needs-pick { border-color: var(--err); background: #fff5f5; }
  .err-grid { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 7px; }
  @media (max-width: 720px) { .err-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); } }
  .err-btn {
    text-align: left; padding: 8px 10px; border-radius: 7px; border: 1.5px solid var(--border);
    background: var(--surface); cursor: pointer; font-family: var(--font);
    display: flex; flex-direction: column; gap: 2px;
  }
  .err-btn:hover:not(:disabled) { border-color: #64748b; background: #f8fafc; }
  .err-btn.suggested { border-color: #93c5fd; background: #eff6ff; }
  .err-btn.selected { border-color: var(--text); background: var(--text); color: #fff; }
  .err-btn.selected .err-sub { color: #cbd5e1; }
  .err-btn.selected .kbd { background: rgba(255,255,255,.2); border-color: rgba(255,255,255,.35); color: #fff; }
  .err-name { font-size: 12px; font-weight: 700; display: flex; align-items: center; gap: 6px; }
  .err-sub { font-size: 10.5px; color: var(--text-soft); }

  .notes-row { display: flex; gap: 10px; align-items: center; flex-wrap: wrap; margin-bottom: 14px; }
  .notes-input {
    flex: 1; min-width: 220px; padding: 8px 11px; border: 1px solid var(--border);
    border-radius: 7px; font-size: 13px; font-family: var(--font);
  }
  .nav-footer {
    display: flex; align-items: center; justify-content: space-between; gap: 10px; flex-wrap: wrap;
    padding-top: 12px; border-top: 1px solid var(--border-soft);
  }
  .toggle-lbl { display: inline-flex; align-items: center; gap: 6px; font-size: 12px; color: var(--text-muted); cursor: pointer; user-select: none; }

  /* Alerts / banners */
  .banner {
    padding: 10px 14px; border-radius: 8px; font-size: 12.5px; display: flex;
    align-items: center; justify-content: space-between; gap: 10px; flex-wrap: wrap;
  }
  .banner-info { background: #eff6ff; border: 1px solid #bfdbfe; color: #1e3a8a; }
  .banner-warn { background: #fffbeb; border: 1px solid #fde68a; color: #92400e; }
  .banner-ok { background: #ecfdf5; border: 1px solid #a7f3d0; color: #065f46; }

  /* Rubric Drawer */
  .rubric-box { padding: 15px 18px; display: none; }
  .rubric-box.open { display: block; }
  .rubric-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 14px; font-size: 12.5px; line-height: 1.5; }
  @media (max-width: 820px) { .rubric-grid { grid-template-columns: 1fr; } }
  .rubric-box h3 { margin: 0 0 8px 0; font-size: 13.5px; }
  .rubric-box ul { margin: 0; padding-left: 18px; }
  .rubric-box li { margin-bottom: 5px; }

  /* Adjudication View */
  .adj-wrap { max-width: 1220px; width: 100%; margin: 0 auto; padding: 16px 18px; display: none; flex-direction: column; gap: 14px; flex: 1; }
  .adj-wrap.active { display: flex; }
  .workspace.hidden { display: none; }
  .upload-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 12px; }
  @media (max-width: 700px) { .upload-grid { grid-template-columns: 1fr; } }
  .upload-card {
    padding: 14px 16px; border: 1.5px dashed var(--border); border-radius: 9px;
    background: var(--surface); display: flex; flex-direction: column; gap: 8px;
  }
  .upload-card.loaded { border-style: solid; border-color: var(--ok); background: #f0fdf4; }
  .kpi-row { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 10px; }
  @media (max-width: 760px) { .kpi-row { grid-template-columns: repeat(2, 1fr); } }
  .kpi-card { padding: 12px 14px; background: var(--surface); border: 1px solid var(--border-soft); border-radius: 9px; }
  .kpi-lbl { font-size: 11px; font-weight: 700; text-transform: uppercase; color: var(--text-soft); }
  .kpi-val { font-size: 22px; font-weight: 800; margin-top: 3px; }
  .kpi-sub { font-size: 11px; color: var(--text-muted); margin-top: 2px; }
  .ab-compare { display: grid; grid-template-columns: 1fr 1fr; gap: 12px; margin-bottom: 14px; }
  @media (max-width: 720px) { .ab-compare { grid-template-columns: 1fr; } }
  .ab-box { padding: 12px 14px; border-radius: 8px; border: 1.5px solid var(--border); background: var(--bg); }
  .ab-box h4 { margin: 0 0 6px 0; font-size: 12.5px; display: flex; justify-content: space-between; align-items: center; }
  .tag {
    display: inline-block; font-family: var(--mono); font-size: 11.5px; font-weight: 700;
    padding: 3px 7px; border-radius: 5px; background: var(--surface); border: 1px solid var(--border);
  }
  .toast {
    position: fixed; bottom: 18px; right: 18px; background: #0f172a; color: #fff;
    padding: 9px 14px; border-radius: 8px; font-size: 12.5px; font-weight: 600;
    box-shadow: 0 8px 24px rgba(15,23,42,.25); opacity: 0; pointer-events: none;
    transition: opacity .2s ease; z-index: 50;
  }
  .toast.show { opacity: 1; }
</style>
</head>
<body>

<header class="topbar">
  <div class="brand">
    <h1>Vitiligo KG Relation Audit Workbench (N = __TOTAL_ITEMS__)</h1>
    <div class="sub">Strictly blinded offline review &middot; Model scores, BioRED tags &amp; DB corroboration withheld</div>
  </div>

  <div class="mode-tabs" role="tablist">
    <button class="mode-tab active" id="tabAnnotate" role="tab" aria-selected="true">1. Blinded Annotate</button>
    <button class="mode-tab" id="tabAdjudicate" role="tab" aria-selected="false">2. Adjudicate A vs B</button>
  </div>

  <div class="topbar-right" id="annotateControls">
    <select id="annotatorSelect" class="pill-select" title="Active annotator profile (isolated localStorage)">
      <option value="annotator_a">Annotator A</option>
      <option value="annotator_b">Annotator B</option>
      <option value="custom">Custom ID...</option>
    </select>
    <label class="btn" title="Resume an existing CSV export">
      Import CSV
      <input type="file" id="importCsvInput" accept=".csv,text/csv" hidden>
    </label>
    <button class="btn btn-primary" id="exportCsvBtn" title="Download 12-column CSV ready for run_extractor_validation_audit.py score">Export CSV</button>
    <button class="btn btn-ghost" id="toggleRubricBtn" title="Toggle rubric and calibration examples">Rubric <span class="kbd">?</span></button>
  </div>
</header>

<!-- MODE 1: BLINDED ANNOTATION -->
<main class="workspace" id="annotateView">
  <aside class="panel sidebar">
    <div class="side-head">
      <div class="prog-row">
        <span class="prog-big" id="progCount">0 / __TOTAL_ITEMS__</span>
        <span class="prog-meta" id="progPct">0.0%</span>
      </div>
      <div class="prog-track"><div class="prog-fill" id="progFill"></div></div>
      <div class="prog-meta" id="paceMeta">Autosaved locally per annotator &middot; 0 issues</div>
      <div class="pred-bars" id="predBars"></div>
    </div>

    <div class="side-filters">
      <input type="search" id="searchInput" class="search-input" placeholder="Search EXT-007, drug, gene, PMID...">
      <div class="filter-chips" id="filterChips">
        <button class="chip active" data-filter="all">All</button>
        <button class="chip" data-filter="unlabeled">Unlabeled</button>
        <button class="chip" data-filter="labeled">Labeled</button>
        <button class="chip" data-filter="issues">Issues</button>
        <button class="chip" data-filter="flagged">Flagged</button>
      </div>
      <select id="predFilter" class="pred-select">
        <option value="ALL">All Predicates</option>
      </select>
    </div>

    <div class="item-list" id="itemList" aria-label="Items list"></div>
  </aside>

  <section class="main-col">
    <div class="panel rubric-box" id="rubricDrawer">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;">
        <h3 style="margin:0;">Annotation Rubric &amp; Known Traps (from extractor-validation-protocol.md)</h3>
        <button class="btn btn-sm" id="closeRubricBtn">Hide <span class="kbd">?</span></button>
      </div>
      <div class="rubric-grid">
        <div>
          <h3>4 Primary Labels (Required)</h3>
          <ul>
            <li><strong>CORRECT (1):</strong> Snippet explicitly supports <code>(subject, predicate, object)</code> in the stated direction. For <code>TREATS</code>, must indicate therapeutic intent/benefit in vitiligo, <em>not</em> endogenous metabolite depletion.</li>
            <li><strong>NEGATED_OR_HEDGED (2):</strong> Explicitly negated (no effect, no association, failed trial) or purely speculative/hypothetical without empirical/established claim.</li>
            <li><strong>DIRECTION_OR_POLARITY_ERROR (3):</strong> Entities interact in the snippet, but polarity or direction is wrong (e.g. drug <em>causes</em> vitiligo labeled <code>TREATS</code>; metabolite <em>depleted</em> in vitiligo labeled <code>TREATS</code>; <code>B&rarr;A</code> flipped as <code>A&rarr;B</code>; <code>INHIBITS</code> vs <code>ACTIVATES</code> reversed).</li>
            <li><strong>FALSE_POSITIVE_UNRELATED (4):</strong> Co-mention without asserted relation, entity/alias collision, wrong disease across sentences, or boilerplate/table noise.</li>
          </ul>
        </div>
        <div>
          <h3>Error Codes (Required when Label &ne; CORRECT)</h3>
          <ul>
            <li><strong>NEGATION (q):</strong> Explicit negation or null/failed outcome.</li>
            <li><strong>SPECULATION (w):</strong> Hedged hypothesis (<em>may, could, proposed</em>) without claim of effect.</li>
            <li><strong>CO_ADMINISTRATION (e):</strong> Effect attributed to a combination partner, not the subject alone.</li>
            <li><strong>WRONG_DIRECTION (r):</strong> Reversed direction, polarity flip (<code>TREATS&harr;CAUSES</code>, <code>INHIBITS&harr;ACTIVATES</code>), or endogenous depletion mapped to <code>TREATS</code>.</li>
            <li><strong>ENTITY_MISMATCH (t):</strong> Wrong entity/species/disease normalization or cross-sentence disease confusion.</li>
            <li><strong>TABLE_OR_NOISE (y):</strong> Unparseable fragment, bibliography, or unrelated co-occurrence.</li>
          </ul>
        </div>
      </div>
    </div>

    <div id="validationBanner" class="banner banner-info" style="display:none;"></div>

    <article class="panel card" id="reviewCard">
      <div class="card-meta">
        <div class="meta-left">
          <span class="item-badge" id="cardItemId">EXT-001</span>
          <span class="prog-meta" id="cardPos">(1 / __TOTAL_ITEMS__)</span>
          <span class="sec-badge" id="cardSection">DISCUSS</span>
          <a class="src-link" id="cardSourceLink" href="#" target="_blank" rel="noopener noreferrer">PubMed</a>
        </div>
        <div class="meta-left">
          <button class="btn btn-sm" id="flagBtn" title="Bookmark for double-check">Flag <span class="kbd">f</span></button>
          <button class="btn btn-sm" id="clearRowBtn" title="Clear current row label">Clear</button>
        </div>
      </div>

      <div class="triple-banner">
        <div class="ent-box ent-sub">
          <span id="cardSubject">Subject</span>
          <span class="ent-kind" id="cardSubjectKind">DRUG</span>
        </div>
        <span class="pred-pill pred-TREATS" id="cardPredicate">TREATS</span>
        <div class="ent-box ent-obj">
          <span id="cardObject">Object</span>
          <span class="ent-kind" id="cardObjectKind">DISEASE</span>
        </div>
      </div>

      <div class="snippet-wrap">
        <div class="snippet-label">
          <span>Quoted Evidence Snippet (Judge strictly from text; open source link only if truncated)</span>
          <span><mark class="hl-sub">Subject</mark> &nbsp;<mark class="hl-obj">Object</mark></span>
        </div>
        <p class="snippet-text" id="cardSnippet"></p>
      </div>

      <div class="section-lbl">
        <span>Step 1 &mdash; Choose Label</span>
        <span style="font-weight:500;text-transform:none;">Shortcuts: <span class="kbd">1</span> <span class="kbd">2</span> <span class="kbd">3</span> <span class="kbd">4</span></span>
      </div>
      <div class="label-grid" id="labelGrid">
        <button class="choice-btn" data-label="CORRECT">
          <div class="choice-top"><span class="kbd">1</span> CORRECT</div>
          <div class="choice-desc">Explicitly supports (subject, predicate, object) in stated direction. Sets error_code = NONE.</div>
        </button>
        <button class="choice-btn" data-label="NEGATED_OR_HEDGED">
          <div class="choice-top"><span class="kbd">2</span> NEGATED_OR_HEDGED</div>
          <div class="choice-desc">Explicitly negated / null trial outcome, or purely speculative without support.</div>
        </button>
        <button class="choice-btn" data-label="DIRECTION_OR_POLARITY_ERROR">
          <div class="choice-top"><span class="kbd">3</span> DIRECTION_OR_POLARITY_ERROR</div>
          <div class="choice-desc">Polarity flipped (TREATS&harr;CAUSES, INHIBITS&harr;ACTIVATES), reversed A&harr;B, or depleted metabolite&rarr;TREATS.</div>
        </button>
        <button class="choice-btn" data-label="FALSE_POSITIVE_UNRELATED">
          <div class="choice-top"><span class="kbd">4</span> FALSE_POSITIVE_UNRELATED</div>
          <div class="choice-desc">Co-mention without asserted relation, entity/disease mismatch, or table/boilerplate noise.</div>
        </button>
      </div>

      <div class="error-box disabled" id="errorBox">
        <div class="section-lbl">
          <span id="errorBoxTitle">Step 2 &mdash; Primary Error Code (Required when Label &ne; CORRECT)</span>
          <span style="font-weight:500;text-transform:none;">Shortcuts: <span class="kbd">q</span> <span class="kbd">w</span> <span class="kbd">e</span> <span class="kbd">r</span> <span class="kbd">t</span> <span class="kbd">y</span></span>
        </div>
        <div class="err-grid" id="errorGrid">
          <button class="err-btn" data-err="NEGATION"><span class="err-name"><span class="kbd">q</span> NEGATION</span><span class="err-sub">Explicit negation / null</span></button>
          <button class="err-btn" data-err="SPECULATION"><span class="err-name"><span class="kbd">w</span> SPECULATION</span><span class="err-sub">Hedged / hypothetical</span></button>
          <button class="err-btn" data-err="CO_ADMINISTRATION"><span class="err-name"><span class="kbd">e</span> CO_ADMINISTRATION</span><span class="err-sub">Combo partner effect</span></button>
          <button class="err-btn" data-err="WRONG_DIRECTION"><span class="err-name"><span class="kbd">r</span> WRONG_DIRECTION</span><span class="err-sub">Reversed / depletion trap</span></button>
          <button class="err-btn" data-err="ENTITY_MISMATCH"><span class="err-name"><span class="kbd">t</span> ENTITY_MISMATCH</span><span class="err-sub">Wrong entity / disease</span></button>
          <button class="err-btn" data-err="TABLE_OR_NOISE"><span class="err-name"><span class="kbd">y</span> TABLE_OR_NOISE</span><span class="err-sub">Noise / unrelated co-mention</span></button>
        </div>
      </div>

      <div class="notes-row">
        <input type="text" id="notesInput" class="notes-input" placeholder="Optional brief note (press 'n' to focus, Esc to return to shortcuts)...">
      </div>

      <div class="nav-footer">
        <div style="display:flex;gap:7px;flex-wrap:wrap;">
          <button class="btn" id="prevBtn">&larr; Prev <span class="kbd">&larr;</span></button>
          <button class="btn" id="nextBtn">Next &rarr; <span class="kbd">&rarr;</span></button>
          <button class="btn" id="nextUnlabeledBtn">Next Unlabeled <span class="kbd">u</span></button>
        </div>
        <label class="toggle-lbl">
          <input type="checkbox" id="autoAdvanceChk" checked>
          Auto-advance after completing a row
        </label>
      </div>
    </article>
  </section>
</main>

<!-- MODE 2: JOINT ADJUDICATION A vs B -->
<section class="adj-wrap" id="adjudicateView">
  <div class="panel card">
    <div style="display:flex;justify-content:space-between;align-items:center;gap:12px;flex-wrap:wrap;margin-bottom:12px;">
      <div>
        <h2 style="margin:0;font-size:16px;">Joint Adjudication Workspace (Annotator A vs. Annotator B)</h2>
        <div class="prog-meta">Runs 100% locally in your browser. Unanimous items auto-confirm; resolve only disagreements, then export <code>adjudicated.csv</code>.</div>
      </div>
      <div style="display:flex;gap:8px;flex-wrap:wrap;">
        <button class="btn btn-ok" id="exportAdjBtn" disabled>Export adjudicated.csv</button>
      </div>
    </div>

    <div class="upload-grid">
      <div class="upload-card" id="uploadCardA">
        <strong>Annotator A CSV</strong>
        <input type="file" id="adjFileA" accept=".csv,text/csv">
        <span class="prog-meta" id="adjStatusA">No file loaded yet</span>
      </div>
      <div class="upload-card" id="uploadCardB">
        <strong>Annotator B CSV</strong>
        <input type="file" id="adjFileB" accept=".csv,text/csv">
        <span class="prog-meta" id="adjStatusB">No file loaded yet</span>
      </div>
    </div>
  </div>

  <div class="kpi-row" id="adjKpis" style="display:none;">
    <div class="kpi-card">
      <div class="kpi-lbl">Shared Valid Items</div>
      <div class="kpi-val" id="kpiShared">0</div>
      <div class="kpi-sub" id="kpiUnanimous">0 unanimous</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-lbl">4-Way Cohen's &kappa;</div>
      <div class="kpi-val" id="kpiKappa4">&mdash;</div>
      <div class="kpi-sub" id="kpiObs4">Observed agreement: &mdash;</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-lbl">Binary Cohen's &kappa;</div>
      <div class="kpi-val" id="kpiKappaBin">&mdash;</div>
      <div class="kpi-sub">CORRECT vs. non-CORRECT</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-lbl">Disagreements Resolved</div>
      <div class="kpi-val" id="kpiResolved">0 / 0</div>
      <div class="kpi-sub" id="kpiErrOnly">0 label &middot; 0 error-code diffs</div>
    </div>
  </div>

  <div class="panel card" id="adjCard" style="display:none;">
    <div class="card-meta">
      <div class="meta-left">
        <span class="item-badge" id="adjItemId">EXT-001</span>
        <span class="prog-meta" id="adjPos">(1 / 1)</span>
        <span class="sec-badge" id="adjSection">RESULTS</span>
        <a class="src-link" id="adjSourceLink" href="#" target="_blank" rel="noopener noreferrer">PubMed</a>
      </div>
      <div class="meta-left">
        <label class="toggle-lbl">
          <input type="checkbox" id="adjIncludeErrDiffs">
          Also review error_code-only diffs
        </label>
      </div>
    </div>

    <div class="triple-banner">
      <div class="ent-box ent-sub"><span id="adjSubject"></span><span class="ent-kind" id="adjSubjectKind"></span></div>
      <span class="pred-pill" id="adjPredicate"></span>
      <div class="ent-box ent-obj"><span id="adjObject"></span><span class="ent-kind" id="adjObjectKind"></span></div>
    </div>

    <div class="snippet-wrap">
      <div class="snippet-label"><span>Quoted Evidence Snippet</span></div>
      <p class="snippet-text" id="adjSnippet"></p>
    </div>

    <div class="ab-compare">
      <div class="ab-box">
        <h4>
          <span>Annotator A</span>
          <button class="btn btn-sm btn-primary" id="acceptABtn">Accept A <span class="kbd">a</span></button>
        </h4>
        <div style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:6px;">
          <span class="tag" id="adjALabel"></span>
          <span class="tag" id="adjAErr"></span>
        </div>
        <div class="prog-meta" id="adjANotes"></div>
      </div>
      <div class="ab-box">
        <h4>
          <span>Annotator B</span>
          <button class="btn btn-sm btn-primary" id="acceptBBtn">Accept B <span class="kbd">b</span></button>
        </h4>
        <div style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:6px;">
          <span class="tag" id="adjBLabel"></span>
          <span class="tag" id="adjBErr"></span>
        </div>
        <div class="prog-meta" id="adjBNotes"></div>
      </div>
    </div>

    <div class="section-lbl"><span>Consensus Adjudicated Decision</span></div>
    <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:center;margin-bottom:12px;">
      <select id="adjLabelSelect" class="pill-select">
        <option value="">-- Select Consensus Label --</option>
        <option value="CORRECT">CORRECT</option>
        <option value="NEGATED_OR_HEDGED">NEGATED_OR_HEDGED</option>
        <option value="DIRECTION_OR_POLARITY_ERROR">DIRECTION_OR_POLARITY_ERROR</option>
        <option value="FALSE_POSITIVE_UNRELATED">FALSE_POSITIVE_UNRELATED</option>
      </select>
      <select id="adjErrSelect" class="pill-select">
        <option value="NONE">NONE</option>
        <option value="NEGATION">NEGATION</option>
        <option value="SPECULATION">SPECULATION</option>
        <option value="CO_ADMINISTRATION">CO_ADMINISTRATION</option>
        <option value="WRONG_DIRECTION">WRONG_DIRECTION</option>
        <option value="ENTITY_MISMATCH">ENTITY_MISMATCH</option>
        <option value="TABLE_OR_NOISE">TABLE_OR_NOISE</option>
      </select>
      <input type="text" id="adjNotesInput" class="notes-input" placeholder="Adjudication rationale (optional)...">
    </div>

    <div class="nav-footer">
      <div style="display:flex;gap:7px;">
        <button class="btn" id="adjPrevBtn">&larr; Prev Disagreement</button>
        <button class="btn" id="adjNextBtn">Next Disagreement &rarr;</button>
        <button class="btn" id="adjNextUnresolvedBtn">Next Unresolved</button>
      </div>
      <span class="prog-meta" id="adjCardStatus"></span>
    </div>
  </div>
</section>

<div class="toast" id="toast"></div>

<script>
(() => {
  "use strict";

  const ITEMS = __BLIND_ITEMS_JSON__;
  const ITEMS_BY_ID = Object.fromEntries(ITEMS.map((it) => [it.item_id, it]));
  const VALID_LABELS = ["CORRECT", "NEGATED_OR_HEDGED", "DIRECTION_OR_POLARITY_ERROR", "FALSE_POSITIVE_UNRELATED"];
  const VALID_ERROR_CODES = ["NONE", "NEGATION", "SPECULATION", "CO_ADMINISTRATION", "WRONG_DIRECTION", "ENTITY_MISMATCH", "TABLE_OR_NOISE"];
  const CSV_HEADERS = ["item_id","subject_name","subject_kind","predicate","object_name","object_kind","section","source_id","snippet","label","error_code","notes"];
  const PRIMARY_SECTIONS = new Set(["RESULTS", "ABSTRACT", "CASE", "REGISTRY", "abstract", "title"]);
  const SUGGESTED_ERRORS = {
    NEGATED_OR_HEDGED: new Set(["NEGATION", "SPECULATION"]),
    DIRECTION_OR_POLARITY_ERROR: new Set(["WRONG_DIRECTION", "CO_ADMINISTRATION"]),
    FALSE_POSITIVE_UNRELATED: new Set(["ENTITY_MISMATCH", "TABLE_OR_NOISE", "CO_ADMINISTRATION"])
  };

  let annotatorId = localStorage.getItem("vitiligo_rel_active_annotator") || "annotator_a";
  let state = {}; // item_id -> { label, error_code, notes, flagged, updated_at }
  let currentFilter = "all";
  let currentPred = "ALL";
  let searchQuery = "";
  let filteredIds = ITEMS.map((x) => x.item_id);
  let activeId = ITEMS[0] ? ITEMS[0].item_id : "";
  let sessionStartMs = Date.now();
  let sessionCompletedCount = 0;

  // Adjudication state
  let adjA = null;
  let adjB = null;
  let adjDecisions = {}; // item_id -> { label, error_code, notes }
  let adjQueue = [];
  let adjIndex = 0;

  const $ = (id) => document.getElementById(id);

  function showToast(msg) {
    const t = $("toast");
    t.textContent = msg;
    t.classList.add("show");
    clearTimeout(showToast._timer);
    showToast._timer = setTimeout(() => t.classList.remove("show"), 2300);
  }

  function storageKey(id) {
    return "vitiligo_rel_audit_v1_" + id;
  }

  function loadState() {
    try {
      const raw = localStorage.getItem(storageKey(annotatorId));
      state = raw ? JSON.parse(raw) : {};
    } catch {
      state = {};
    }
  }

  function saveState() {
    try {
      localStorage.setItem(storageKey(annotatorId), JSON.stringify(state));
    } catch {
      showToast("Warning: browser storage quota full; export CSV now.");
    }
  }

  function getRowState(id) {
    return state[id] || { label: "", error_code: "", notes: "", flagged: false };
  }

  function isRowIssue(st) {
    if (!st.label) return false;
    if (st.label === "CORRECT" && st.error_code && st.error_code !== "NONE") return true;
    if (st.label !== "CORRECT" && (!st.error_code || st.error_code === "NONE")) return true;
    return false;
  }

  function isRowComplete(st) {
    if (!st.label || !VALID_LABELS.includes(st.label)) return false;
    if (st.label === "CORRECT") return (st.error_code || "NONE") === "NONE";
    return Boolean(st.error_code && st.error_code !== "NONE" && VALID_ERROR_CODES.includes(st.error_code));
  }

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function escapeRegex(str) {
    return str.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
  }

  function highlightSnippet(snippet, sub, obj) {
    const terms = [];
    if (sub && sub.length >= 2) terms.push({ text: sub, cls: "hl-sub" });
    if (obj && obj.length >= 2) terms.push({ text: obj, cls: "hl-obj" });
    if (!terms.length) return escapeHtml(snippet);

    // Collect non-overlapping match intervals on raw snippet text
    const intervals = [];
    const low = snippet.toLowerCase();
    for (const term of terms) {
      const rx = new RegExp(escapeRegex(term.text), "gi");
      let m;
      while ((m = rx.exec(snippet)) !== null) {
        intervals.push({ start: m.index, end: m.index + m[0].length, cls: term.cls });
        if (m[0].length === 0) break;
      }
    }
    if (!intervals.length) return escapeHtml(snippet);

    // Character-level bitmask: 1=sub, 2=obj, 3=both
    const mask = new Uint8Array(snippet.length);
    for (const iv of intervals) {
      const bit = iv.cls === "hl-sub" ? 1 : 2;
      for (let i = iv.start; i < iv.end; i++) mask[i] |= bit;
    }
    let out = "";
    let i = 0;
    while (i < snippet.length) {
      const cur = mask[i];
      let j = i + 1;
      while (j < snippet.length && mask[j] === cur) j++;
      const chunk = escapeHtml(snippet.slice(i, j));
      if (cur === 1) out += '<mark class="hl-sub">' + chunk + "</mark>";
      else if (cur === 2) out += '<mark class="hl-obj">' + chunk + "</mark>";
      else if (cur === 3) out += '<mark class="hl-both">' + chunk + "</mark>";
      else out += chunk;
      i = j;
    }
    return out;
  }

  function computeFilteredIds() {
    const q = searchQuery.trim().toLowerCase();
    filteredIds = ITEMS.filter((it) => {
      if (currentPred !== "ALL" && it.predicate !== currentPred) return false;
      const st = getRowState(it.item_id);
      if (currentFilter === "unlabeled" && isRowComplete(st)) return false;
      if (currentFilter === "labeled" && !isRowComplete(st)) return false;
      if (currentFilter === "issues" && !isRowIssue(st)) return false;
      if (currentFilter === "flagged" && !st.flagged) return false;
      if (q) {
        const hay = (it.item_id + " " + it.subject_name + " " + it.predicate + " " + it.object_name + " " + it.source_id + " " + it.snippet + " " + (st.notes || "")).toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    }).map((it) => it.item_id);

    if (filteredIds.length && !filteredIds.includes(activeId)) {
      activeId = filteredIds[0];
    }
  }

  function renderProgress() {
    let complete = 0;
    let issues = 0;
    const predDone = {};
    const predTotal = {};
    for (const it of ITEMS) {
      predTotal[it.predicate] = (predTotal[it.predicate] || 0) + 1;
      const st = getRowState(it.item_id);
      if (isRowComplete(st)) {
        complete++;
        predDone[it.predicate] = (predDone[it.predicate] || 0) + 1;
      }
      if (isRowIssue(st)) issues++;
    }
    const pct = ITEMS.length ? (100 * complete) / ITEMS.length : 0;
    $("progCount").textContent = complete + " / " + ITEMS.length;
    $("progPct").textContent = pct.toFixed(1) + "%";
    $("progFill").style.width = pct.toFixed(1) + "%";

    let etaStr = "";
    if (sessionCompletedCount >= 3 && complete < ITEMS.length) {
      const mins = (Date.now() - sessionStartMs) / 60000;
      const rate = sessionCompletedCount / Math.max(mins, 0.1);
      const remMins = Math.round((ITEMS.length - complete) / Math.max(rate, 0.1));
      etaStr = " · ~" + remMins + " min left";
    }
    $("paceMeta").textContent = "Autosaved (" + annotatorId + ") · " + issues + " issue" + (issues === 1 ? "" : "s") + etaStr;

    const order = ["TREATS", "CAUSES", "INHIBITS", "ACTIVATES", "ASSOCIATED_WITH", "TARGETS"];
    $("predBars").innerHTML = order.map((p) => {
      const d = predDone[p] || 0;
      const t = predTotal[p] || 0;
      const w = t ? (100 * d) / t : 0;
      return (
        '<div class="pred-mini">' +
        '<div class="pred-mini-top"><span>' + p.replace("ASSOCIATED_WITH", "ASSOC") + '</span><span>' + d + "/" + t + "</span></div>" +
        '<div class="pred-mini-bar"><div class="pred-mini-fill" style="width:' + w.toFixed(0) + '%"></div></div>' +
        "</div>"
      );
    }).join("");

    const banner = $("validationBanner");
    if (issues > 0) {
      banner.className = "banner banner-warn";
      banner.style.display = "flex";
      banner.innerHTML =
        "<span><strong>" + issues + " row(s)</strong> need an error_code (non-CORRECT rows cannot leave error_code as NONE).</span>" +
        '<button class="btn btn-sm" id="jumpIssueBtn">Jump to issue</button>';
      $("jumpIssueBtn").onclick = () => {
        const bad = ITEMS.find((it) => isRowIssue(getRowState(it.item_id)));
        if (bad) { activeId = bad.item_id; renderAll(); }
      };
    } else if (complete === ITEMS.length && ITEMS.length > 0) {
      banner.className = "banner banner-ok";
      banner.style.display = "flex";
      banner.innerHTML =
        "<span><strong>All " + ITEMS.length + " rows are complete and schema-valid!</strong> Ready to export CSV.</span>" +
        '<button class="btn btn-sm btn-ok" id="bannerExportBtn">Export ' + escapeHtml(annotatorId) + ".csv</button>";
      $("bannerExportBtn").onclick = exportCurrentCsv;
    } else {
      banner.style.display = "none";
    }
  }

  function renderList() {
    const container = $("itemList");
    if (!filteredIds.length) {
      container.innerHTML = '<div style="padding:18px;text-align:center;color:#64748b;font-size:12.5px;">No items match current filter.</div>';
      return;
    }
    container.innerHTML = filteredIds.map((id) => {
      const it = ITEMS_BY_ID[id];
      const st = getRowState(id);
      const dotCls = isRowIssue(st) ? "ISSUE" : (st.label || "");
      const act = id === activeId ? " active" : "";
      const flag = st.flagged ? '<span class="flag-star" title="Flagged">&#9733;</span>' : "";
      return (
        '<button class="list-row' + act + '" data-id="' + id + '">' +
        '<span class="status-dot ' + dotCls + '"></span>' +
        '<div class="row-main">' +
        '<div class="row-id"><span>' + escapeHtml(id) + "</span>" + flag + '<span style="font-weight:500;color:#64748b;font-size:10px;margin-left:auto;">' + escapeHtml(it.predicate) + "</span></div>" +
        '<div class="row-triple">' + escapeHtml(it.subject_name) + " &rarr; " + escapeHtml(it.object_name) + "</div>" +
        "</div></button>"
      );
    }).join("");

    container.querySelectorAll(".list-row").forEach((btn) => {
      btn.onclick = () => {
        activeId = btn.dataset.id;
        renderCard();
        renderListHighlight();
      };
    });
    renderListHighlight();
  }

  function renderListHighlight() {
    const rows = $("itemList").querySelectorAll(".list-row");
    rows.forEach((btn) => {
      const isAct = btn.dataset.id === activeId;
      btn.classList.toggle("active", isAct);
      if (isAct) btn.scrollIntoView({ block: "nearest" });
    });
  }

  function renderCard() {
    const it = ITEMS_BY_ID[activeId];
    if (!it) return;
    const st = getRowState(activeId);
    const globalIdx = ITEMS.findIndex((x) => x.item_id === activeId);

    $("cardItemId").textContent = it.item_id;
    $("cardPos").textContent = "(" + (globalIdx + 1) + " / " + ITEMS.length + ")";
    const secEl = $("cardSection");
    secEl.textContent = it.section;
    secEl.className = "sec-badge" + (PRIMARY_SECTIONS.has(it.section) ? " primary" : "");

    const link = $("cardSourceLink");
    link.textContent = (it.source_label || it.source_id) + " ↗";
    if (it.source_url) {
      link.href = it.source_url;
      link.style.pointerEvents = "auto";
    } else {
      link.removeAttribute("href");
      link.style.pointerEvents = "none";
    }

    $("cardSubject").textContent = it.subject_name;
    $("cardSubjectKind").textContent = it.subject_kind;
    $("cardObject").textContent = it.object_name;
    $("cardObjectKind").textContent = it.object_kind;
    const predEl = $("cardPredicate");
    predEl.textContent = it.predicate;
    predEl.className = "pred-pill pred-" + it.predicate;

    $("cardSnippet").innerHTML = highlightSnippet(it.snippet, it.subject_name, it.object_name);

    $("flagBtn").innerHTML = (st.flagged ? "&#9733; Flagged " : "Flag ") + '<span class="kbd">f</span>';
    $("flagBtn").style.borderColor = st.flagged ? "#d97706" : "";
    $("flagBtn").style.background = st.flagged ? "#fffbeb" : "";

    // Labels
    $("labelGrid").querySelectorAll(".choice-btn").forEach((btn) => {
      const lbl = btn.dataset.label;
      btn.className = "choice-btn" + (st.label === lbl ? " sel-" + lbl : "");
    });

    // Error codes
    const needsErr = Boolean(st.label && st.label !== "CORRECT");
    const errBox = $("errorBox");
    errBox.className = "error-box" + (!needsErr ? " disabled" : (!st.error_code || st.error_code === "NONE" ? " needs-pick" : ""));
    $("errorBoxTitle").textContent = !st.label
      ? "Step 2 — Primary Error Code (Enabled when Label ≠ CORRECT)"
      : st.label === "CORRECT"
        ? "Step 2 — Error Code automatically set to NONE for CORRECT"
        : "Step 2 — Pick Primary Error Code (Required for " + st.label + ")";

    const suggested = SUGGESTED_ERRORS[st.label] || new Set();
    $("errorGrid").querySelectorAll(".err-btn").forEach((btn) => {
      const code = btn.dataset.err;
      btn.disabled = !needsErr;
      btn.className = "err-btn";
      if (needsErr && st.error_code === code) btn.classList.add("selected");
      else if (needsErr && suggested.has(code)) btn.classList.add("suggested");
    });

    const notesEl = $("notesInput");
    if (notesEl.value !== (st.notes || "")) notesEl.value = st.notes || "";
  }

  function renderAll() {
    computeFilteredIds();
    renderProgress();
    renderList();
    renderCard();
  }

  function updateRow(patch, maybeAdvance) {
    const prev = getRowState(activeId);
    const wasComplete = isRowComplete(prev);
    const next = { ...prev, ...patch, updated_at: new Date().toISOString() };
    state[activeId] = next;
    saveState();
    const nowComplete = isRowComplete(next);
    if (!wasComplete && nowComplete) sessionCompletedCount++;

    renderProgress();
    renderList();
    renderCard();

    if (maybeAdvance && nowComplete && $("autoAdvanceChk").checked) {
      setTimeout(() => goNextUnlabeledOrNext(), 140);
    }
  }

  function selectLabel(lbl) {
    if (lbl === "CORRECT") {
      updateRow({ label: "CORRECT", error_code: "NONE" }, true);
    } else {
      const prev = getRowState(activeId);
      const keepErr = prev.label === lbl && prev.error_code && prev.error_code !== "NONE" ? prev.error_code : "";
      updateRow({ label: lbl, error_code: keepErr }, false);
    }
  }

  function selectErrorCode(code) {
    const prev = getRowState(activeId);
    if (!prev.label || prev.label === "CORRECT") {
      showToast("Pick label 2, 3, or 4 first before setting an error code.");
      return;
    }
    updateRow({ error_code: code }, true);
  }

  function stepNav(delta) {
    if (!filteredIds.length) return;
    const idx = filteredIds.indexOf(activeId);
    const nextIdx = Math.max(0, Math.min(filteredIds.length - 1, (idx === -1 ? 0 : idx) + delta));
    activeId = filteredIds[nextIdx];
    renderCard();
    renderListHighlight();
  }

  function goNextUnlabeledOrNext() {
    const startIdx = ITEMS.findIndex((x) => x.item_id === activeId);
    for (let off = 1; off <= ITEMS.length; off++) {
      const cand = ITEMS[(startIdx + off) % ITEMS.length];
      if (!isRowComplete(getRowState(cand.item_id))) {
        activeId = cand.item_id;
        computeFilteredIds();
        if (!filteredIds.includes(activeId)) {
          currentFilter = "all";
          currentPred = "ALL";
          searchQuery = "";
          $("searchInput").value = "";
          $("predFilter").value = "ALL";
          syncFilterChips();
          computeFilteredIds();
        }
        renderList();
        renderCard();
        return;
      }
    }
    stepNav(1);
  }

  function syncFilterChips() {
    $("filterChips").querySelectorAll(".chip").forEach((c) => {
      c.classList.toggle("active", c.dataset.filter === currentFilter);
    });
  }

  // RFC-4180 CSV parser & serializer
  function parseCsv(text) {
    const rows = [];
    let row = [];
    let field = "";
    let inQuotes = false;
    for (let i = 0; i < text.length; i++) {
      const ch = text[i];
      if (inQuotes) {
        if (ch === '"') {
          if (text[i + 1] === '"') { field += '"'; i++; }
          else inQuotes = false;
        } else {
          field += ch;
        }
      } else {
        if (ch === '"') inQuotes = true;
        else if (ch === ",") { row.push(field); field = ""; }
        else if (ch === "\r") {
          if (text[i + 1] === "\n") i++;
          row.push(field); rows.push(row); row = []; field = "";
        } else if (ch === "\n") {
          row.push(field); rows.push(row); row = []; field = "";
        } else {
          field += ch;
        }
      }
    }
    if (field.length > 0 || row.length > 0) {
      row.push(field);
      rows.push(row);
    }
    if (!rows.length) return [];
    const header = rows[0].map((h) => h.replace(/^\uFEFF/, "").trim());
    return rows.slice(1).filter((r) => r.some((cell) => cell.trim() !== "")).map((r) => {
      const obj = {};
      header.forEach((h, idx) => { obj[h] = (r[idx] ?? "").trim(); });
      return obj;
    });
  }

  function csvEscape(val) {
    const s = String(val ?? "");
    if (/[",\r\n]/.test(s)) return '"' + s.replace(/"/g, '""') + '"';
    return s;
  }

  function buildCsvString(getDecisionFn) {
    const lines = [CSV_HEADERS.join(",")];
    for (const it of ITEMS) {
      const d = getDecisionFn(it.item_id) || {};
      const row = [
        it.item_id, it.subject_name, it.subject_kind, it.predicate,
        it.object_name, it.object_kind, it.section, it.source_id, it.snippet,
        d.label || "", d.error_code || "", d.notes || ""
      ];
      lines.push(row.map(csvEscape).join(","));
    }
    return lines.join("\r\n") + "\r\n";
  }

  function downloadCsv(filename, content) {
    const blob = new Blob([content], { type: "text/csv;charset=utf-8;" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function exportCurrentCsv() {
    let complete = 0;
    let issues = 0;
    for (const it of ITEMS) {
      const st = getRowState(it.item_id);
      if (isRowComplete(st)) complete++;
      if (isRowIssue(st)) issues++;
    }
    const suffix = complete === ITEMS.length && issues === 0 ? "" : "_partial_" + complete + "of" + ITEMS.length;
    const filename = annotatorId + suffix + ".csv";
    const csvText = buildCsvString((id) => {
      const st = getRowState(id);
      const lbl = st.label || "";
      const err = lbl === "CORRECT" ? "NONE" : (st.error_code || "");
      return { label: lbl, error_code: err, notes: st.notes || "" };
    });
    downloadCsv(filename, csvText);
    if (issues > 0) {
      showToast("Exported " + filename + " (note: " + issues + " row(s) missing error_code)");
    } else if (complete < ITEMS.length) {
      showToast("Saved backup " + filename + " (" + complete + "/" + ITEMS.length + " done)");
    } else {
      showToast("Exported complete valid " + filename + "!");
    }
  }

  // Cohen's kappa (exact match with validation_audit.py)
  function cohensKappa(a, b, categories) {
    const n = a.length;
    if (!n) return { obs: 0, kappa: 0 };
    const idx = Object.fromEntries(categories.map((c, i) => [c, i]));
    const k = categories.length;
    const mat = Array.from({ length: k }, () => Array(k).fill(0));
    for (let i = 0; i < n; i++) {
      if (idx[a[i]] !== undefined && idx[b[i]] !== undefined) mat[idx[a[i]]][idx[b[i]]]++;
    }
    const rowS = mat.map((r) => r.reduce((s, v) => s + v, 0));
    const colS = Array.from({ length: k }, (_, j) => mat.reduce((s, r) => s + r[j], 0));
    let po = 0;
    let pe = 0;
    for (let i = 0; i < k; i++) {
      po += mat[i][i] / n;
      pe += (rowS[i] / n) * (colS[i] / n);
    }
    const kappa = Math.abs(1 - pe) < 1e-12 ? (Math.abs(1 - po) < 1e-12 ? 1 : 0) : (po - pe) / (1 - pe);
    return { obs: po, kappa };
  }

  function loadAdjFile(file, which) {
    const reader = new FileReader();
    reader.onload = () => {
      const rows = parseCsv(String(reader.result || ""));
      const map = {};
      let valid = 0;
      for (const r of rows) {
        const id = (r.item_id || "").trim();
        const lbl = (r.label || "").trim().toUpperCase();
        const rawErr = (r.error_code || "").trim().toUpperCase();
        const err = lbl === "CORRECT" ? "NONE" : rawErr;
        if (id && ITEMS_BY_ID[id] && VALID_LABELS.includes(lbl)) {
          map[id] = { label: lbl, error_code: err, notes: r.notes || "" };
          valid++;
        }
      }
      if (which === "A") {
        adjA = map;
        $("adjStatusA").textContent = file.name + " (" + valid + " valid labeled rows)";
        $("uploadCardA").classList.add("loaded");
      } else {
        adjB = map;
        $("adjStatusB").textContent = file.name + " (" + valid + " valid labeled rows)";
        $("uploadCardB").classList.add("loaded");
      }
      if (adjA && adjB) recomputeAdjudication();
    };
    reader.readAsText(file, "utf-8");
  }

  function recomputeAdjudication() {
    const shared = ITEMS.map((x) => x.item_id).filter((id) => adjA[id] && adjB[id]);
    if (!shared.length) {
      showToast("No overlapping valid labeled item_ids across A and B.");
      return;
    }
    const la = shared.map((id) => adjA[id].label);
    const lb = shared.map((id) => adjB[id].label);
    const ba = la.map((x) => (x === "CORRECT" ? "CORRECT" : "NOT_CORRECT"));
    const bb = lb.map((x) => (x === "CORRECT" ? "CORRECT" : "NOT_CORRECT"));
    const k4 = cohensKappa(la, lb, VALID_LABELS);
    const kb = cohensKappa(ba, bb, ["CORRECT", "NOT_CORRECT"]);

    const includeErr = $("adjIncludeErrDiffs").checked;
    let labelDiffs = 0;
    let errOnlyDiffs = 0;
    adjQueue = [];

    for (const id of shared) {
      const sameLbl = adjA[id].label === adjB[id].label;
      const sameErr = adjA[id].error_code === adjB[id].error_code;
      if (sameLbl && sameErr) {
        adjDecisions[id] = {
          label: adjA[id].label,
          error_code: adjA[id].label === "CORRECT" ? "NONE" : adjA[id].error_code,
          notes: [adjA[id].notes, adjB[id].notes].filter(Boolean).join(" | ")
        };
      } else if (!sameLbl) {
        labelDiffs++;
        adjQueue.push(id);
      } else {
        errOnlyDiffs++;
        if (includeErr) adjQueue.push(id);
        else if (!adjDecisions[id]) {
          adjDecisions[id] = {
            label: adjA[id].label,
            error_code: adjA[id].label === "CORRECT" ? "NONE" : adjA[id].error_code,
            notes: [adjA[id].notes, adjB[id].notes].filter(Boolean).join(" | ")
          };
        }
      }
    }

    $("adjKpis").style.display = "grid";
    $("kpiShared").textContent = String(shared.length);
    $("kpiUnanimous").textContent = (shared.length - labelDiffs) + " label-unanimous";
    $("kpiKappa4").textContent = k4.kappa.toFixed(4);
    $("kpiObs4").textContent = "Observed agreement: " + (100 * k4.obs).toFixed(1) + "%";
    $("kpiKappaBin").textContent = kb.kappa.toFixed(4);
    $("kpiErrOnly").textContent = labelDiffs + " label · " + errOnlyDiffs + " error-code diffs";

    adjIndex = 0;
    renderAdjCard();
    updateAdjProgress();
  }

  function isAdjResolved(id) {
    const d = adjDecisions[id];
    return Boolean(d && isRowComplete(d));
  }

  function updateAdjProgress() {
    const resolved = adjQueue.filter(isAdjResolved).length;
    $("kpiResolved").textContent = resolved + " / " + adjQueue.length;
    $("exportAdjBtn").disabled = !(adjA && adjB);
  }

  function renderAdjCard() {
    if (!adjQueue.length) {
      $("adjCard").style.display = "block";
      $("adjItemId").textContent = "0 Disagreements!";
      $("adjPos").textContent = "100% unanimous";
      $("adjSnippet").textContent = "Annotator A and Annotator B agree on all items in this view. Click Export adjudicated.csv above.";
      return;
    }
    $("adjCard").style.display = "block";
    const id = adjQueue[adjIndex];
    const it = ITEMS_BY_ID[id];
    const a = adjA[id];
    const b = adjB[id];
    const cur = adjDecisions[id] || { label: "", error_code: "NONE", notes: "" };

    $("adjItemId").textContent = id;
    $("adjPos").textContent = "(" + (adjIndex + 1) + " / " + adjQueue.length + ")";
    const secEl = $("adjSection");
    secEl.textContent = it.section;
    secEl.className = "sec-badge" + (PRIMARY_SECTIONS.has(it.section) ? " primary" : "");
    const link = $("adjSourceLink");
    link.textContent = (it.source_label || it.source_id) + " ↗";
    if (it.source_url) link.href = it.source_url;

    $("adjSubject").textContent = it.subject_name;
    $("adjSubjectKind").textContent = it.subject_kind;
    $("adjObject").textContent = it.object_name;
    $("adjObjectKind").textContent = it.object_kind;
    const p = $("adjPredicate");
    p.textContent = it.predicate;
    p.className = "pred-pill pred-" + it.predicate;
    $("adjSnippet").innerHTML = highlightSnippet(it.snippet, it.subject_name, it.object_name);

    $("adjALabel").textContent = a.label;
    $("adjAErr").textContent = a.error_code;
    $("adjANotes").textContent = a.notes ? "Notes: " + a.notes : "No notes";
    $("adjBLabel").textContent = b.label;
    $("adjBErr").textContent = b.error_code;
    $("adjBNotes").textContent = b.notes ? "Notes: " + b.notes : "No notes";

    $("adjLabelSelect").value = cur.label || "";
    $("adjErrSelect").value = cur.label === "CORRECT" ? "NONE" : (cur.error_code || "NONE");
    $("adjErrSelect").disabled = cur.label === "CORRECT";
    $("adjNotesInput").value = cur.notes || "";
    $("adjCardStatus").textContent = isAdjResolved(id) ? "Resolved ✓" : "Unresolved";
  }

  function saveAdjDecision(label, errorCode, notes, advance) {
    if (!adjQueue.length) return;
    const id = adjQueue[adjIndex];
    const cleanErr = label === "CORRECT" ? "NONE" : errorCode;
    adjDecisions[id] = { label, error_code: cleanErr, notes: notes || "" };
    updateAdjProgress();
    renderAdjCard();
    if (advance && isAdjResolved(id) && adjIndex < adjQueue.length - 1) {
      adjIndex++;
      renderAdjCard();
    }
  }

  // Wire events
  $("tabAnnotate").onclick = () => {
    $("tabAnnotate").classList.add("active");
    $("tabAdjudicate").classList.remove("active");
    $("annotateView").classList.remove("hidden");
    $("adjudicateView").classList.remove("active");
    $("annotateControls").style.display = "flex";
  };
  $("tabAdjudicate").onclick = () => {
    $("tabAdjudicate").classList.add("active");
    $("tabAnnotate").classList.remove("active");
    $("annotateView").classList.add("hidden");
    $("adjudicateView").classList.add("active");
    $("annotateControls").style.display = "none";
  };

  $("annotatorSelect").onchange = (e) => {
    let val = e.target.value;
    if (val === "custom") {
      const name = prompt("Enter annotator ID (letters/numbers/underscores):", "annotator_c");
      if (!name || !name.trim()) {
        e.target.value = annotatorId;
        return;
      }
      val = name.trim().toLowerCase().replace(/[^a-z0-9_-]+/g, "_");
      if (![...e.target.options].some((o) => o.value === val)) {
        const opt = document.createElement("option");
        opt.value = val;
        opt.textContent = val;
        e.target.insertBefore(opt, e.target.lastElementChild);
      }
      e.target.value = val;
    }
    annotatorId = val;
    localStorage.setItem("vitiligo_rel_active_annotator", annotatorId);
    loadState();
    sessionStartMs = Date.now();
    sessionCompletedCount = 0;
    renderAll();
    showToast("Switched profile to " + annotatorId);
  };

  $("importCsvInput").onchange = (e) => {
    const file = e.target.files && e.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      const rows = parseCsv(String(reader.result || ""));
      let imported = 0;
      for (const r of rows) {
        const id = (r.item_id || "").trim();
        if (!id || !ITEMS_BY_ID[id]) continue;
        const lbl = (r.label || "").trim().toUpperCase();
        const err = (r.error_code || "").trim().toUpperCase();
        if (lbl || r.notes) {
          state[id] = {
            label: VALID_LABELS.includes(lbl) ? lbl : "",
            error_code: VALID_ERROR_CODES.includes(err) ? err : (lbl === "CORRECT" ? "NONE" : ""),
            notes: r.notes || "",
            flagged: Boolean(getRowState(id).flagged)
          };
          imported++;
        }
      }
      saveState();
      renderAll();
      showToast("Imported " + imported + " annotated rows from " + file.name);
      e.target.value = "";
    };
    reader.readAsText(file, "utf-8");
  };

  $("exportCsvBtn").onclick = exportCurrentCsv;
  $("toggleRubricBtn").onclick = () => $("rubricDrawer").classList.toggle("open");
  $("closeRubricBtn").onclick = () => $("rubricDrawer").classList.remove("open");

  $("searchInput").oninput = (e) => { searchQuery = e.target.value; renderAll(); };
  $("predFilter").onchange = (e) => { currentPred = e.target.value; renderAll(); };
  $("filterChips").querySelectorAll(".chip").forEach((c) => {
    c.onclick = () => { currentFilter = c.dataset.filter; syncFilterChips(); renderAll(); };
  });

  $("labelGrid").querySelectorAll(".choice-btn").forEach((btn) => {
    btn.onclick = () => selectLabel(btn.dataset.label);
  });
  $("errorGrid").querySelectorAll(".err-btn").forEach((btn) => {
    btn.onclick = () => selectErrorCode(btn.dataset.err);
  });
  $("notesInput").oninput = (e) => {
    const prev = getRowState(activeId);
    state[activeId] = { ...prev, notes: e.target.value };
    saveState();
  };
  $("flagBtn").onclick = () => {
    const prev = getRowState(activeId);
    updateRow({ flagged: !prev.flagged }, false);
  };
  $("clearRowBtn").onclick = () => {
    delete state[activeId];
    saveState();
    renderAll();
    showToast("Cleared " + activeId);
  };

  $("prevBtn").onclick = () => stepNav(-1);
  $("nextBtn").onclick = () => stepNav(1);
  $("nextUnlabeledBtn").onclick = goNextUnlabeledOrNext;

  // Adjudication events
  $("adjFileA").onchange = (e) => { if (e.target.files[0]) loadAdjFile(e.target.files[0], "A"); };
  $("adjFileB").onchange = (e) => { if (e.target.files[0]) loadAdjFile(e.target.files[0], "B"); };
  $("adjIncludeErrDiffs").onchange = () => { if (adjA && adjB) recomputeAdjudication(); };
  $("acceptABtn").onclick = () => {
    const id = adjQueue[adjIndex];
    if (!id) return;
    const a = adjA[id];
    saveAdjDecision(a.label, a.error_code, $("adjNotesInput").value || a.notes || "Accepted Annotator A", true);
  };
  $("acceptBBtn").onclick = () => {
    const id = adjQueue[adjIndex];
    if (!id) return;
    const b = adjB[id];
    saveAdjDecision(b.label, b.error_code, $("adjNotesInput").value || b.notes || "Accepted Annotator B", true);
  };
  $("adjLabelSelect").onchange = () => {
    const lbl = $("adjLabelSelect").value;
    const err = lbl === "CORRECT" ? "NONE" : $("adjErrSelect").value;
    saveAdjDecision(lbl, err, $("adjNotesInput").value, false);
  };
  $("adjErrSelect").onchange = () => {
    saveAdjDecision($("adjLabelSelect").value, $("adjErrSelect").value, $("adjNotesInput").value, false);
  };
  $("adjNotesInput").oninput = () => {
    if (!adjQueue.length) return;
    const id = adjQueue[adjIndex];
    const cur = adjDecisions[id] || { label: $("adjLabelSelect").value, error_code: $("adjErrSelect").value };
    adjDecisions[id] = { ...cur, notes: $("adjNotesInput").value };
  };
  $("adjPrevBtn").onclick = () => { if (adjIndex > 0) { adjIndex--; renderAdjCard(); } };
  $("adjNextBtn").onclick = () => { if (adjIndex < adjQueue.length - 1) { adjIndex++; renderAdjCard(); } };
  $("adjNextUnresolvedBtn").onclick = () => {
    for (let off = 1; off <= adjQueue.length; off++) {
      const idx = (adjIndex + off) % adjQueue.length;
      if (!isAdjResolved(adjQueue[idx])) { adjIndex = idx; renderAdjCard(); return; }
    }
    showToast("All disagreements resolved!");
  };
  $("exportAdjBtn").onclick = () => {
    const unresolved = adjQueue.filter((id) => !isAdjResolved(id)).length;
    const fname = unresolved === 0 ? "adjudicated.csv" : "adjudicated_partial_" + unresolved + "left.csv";
    const csvText = buildCsvString((id) => adjDecisions[id] || { label: "", error_code: "", notes: "" });
    downloadCsv(fname, csvText);
    showToast("Exported " + fname + (unresolved ? " (" + unresolved + " unresolved)" : " (100% resolved!)"));
  };

  // Global keyboard shortcuts (Annotate + Adjudicate modes)
  document.addEventListener("keydown", (e) => {
    const tag = (e.target && e.target.tagName) || "";
    if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") {
      if (e.key === "Escape") { e.target.blur(); }
      return;
    }
    if (e.metaKey || e.ctrlKey || e.altKey) return;
    const k = e.key.toLowerCase();
    if ($("adjudicateView").classList.contains("active")) {
      if (k === "a") { e.preventDefault(); $("acceptABtn").click(); }
      else if (k === "b") { e.preventDefault(); $("acceptBBtn").click(); }
      else if (e.key === "ArrowLeft") { e.preventDefault(); $("adjPrevBtn").click(); }
      else if (e.key === "ArrowRight") { e.preventDefault(); $("adjNextBtn").click(); }
      return;
    }
    if (k === "1") { e.preventDefault(); selectLabel("CORRECT"); }
    else if (k === "2") { e.preventDefault(); selectLabel("NEGATED_OR_HEDGED"); }
    else if (k === "3") { e.preventDefault(); selectLabel("DIRECTION_OR_POLARITY_ERROR"); }
    else if (k === "4") { e.preventDefault(); selectLabel("FALSE_POSITIVE_UNRELATED"); }
    else if (k === "q") { e.preventDefault(); selectErrorCode("NEGATION"); }
    else if (k === "w") { e.preventDefault(); selectErrorCode("SPECULATION"); }
    else if (k === "e") { e.preventDefault(); selectErrorCode("CO_ADMINISTRATION"); }
    else if (k === "r") { e.preventDefault(); selectErrorCode("WRONG_DIRECTION"); }
    else if (k === "t") { e.preventDefault(); selectErrorCode("ENTITY_MISMATCH"); }
    else if (k === "y") { e.preventDefault(); selectErrorCode("TABLE_OR_NOISE"); }
    else if (e.key === "ArrowLeft" || k === "k") { e.preventDefault(); stepNav(-1); }
    else if (e.key === "ArrowRight" || k === "j") { e.preventDefault(); stepNav(1); }
    else if (k === "u") { e.preventDefault(); goNextUnlabeledOrNext(); }
    else if (k === "f") { e.preventDefault(); $("flagBtn").click(); }
    else if (k === "n") { e.preventDefault(); $("notesInput").focus(); }
    else if (e.key === "?") { e.preventDefault(); $("rubricDrawer").classList.toggle("open"); }
  });

  // Populate predicate filter dynamically from embedded ITEMS
  (() => {
    const counts = {};
    for (const it of ITEMS) counts[it.predicate] = (counts[it.predicate] || 0) + 1;
    const sel = $("predFilter");
    sel.innerHTML = '<option value="ALL">All Predicates (' + ITEMS.length + ")</option>";
    const order = ["TREATS", "CAUSES", "INHIBITS", "ACTIVATES", "ASSOCIATED_WITH", "TARGETS"];
    const preds = [...order.filter((p) => counts[p]), ...Object.keys(counts).filter((p) => !order.includes(p)).sort()];
    for (const p of preds) {
      const opt = document.createElement("option");
      opt.value = p;
      opt.textContent = p + " (" + counts[p] + (p === "TARGETS" && counts[p] === 49 ? ", 100% census" : "") + ")";
      sel.appendChild(opt);
    }
  })();

  // Boot
  if (![...$("annotatorSelect").options].some((o) => o.value === annotatorId)) {
    const opt = document.createElement("option");
    opt.value = annotatorId;
    opt.textContent = annotatorId;
    $("annotatorSelect").insertBefore(opt, $("annotatorSelect").lastElementChild);
  }
  $("annotatorSelect").value = annotatorId;
  loadState();
  renderAll();
})();
</script>
</body>
</html>
"""
