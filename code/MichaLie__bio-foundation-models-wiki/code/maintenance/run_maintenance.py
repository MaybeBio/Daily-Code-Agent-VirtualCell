#!/usr/bin/env python3
"""Run deterministic, FAIR, structural, and optional live-link maintenance gates."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any

try:
    from jsonschema import Draft202012Validator, FormatChecker
    from referencing import Registry, Resource
except ImportError as exc:  # pragma: no cover - explicit operator guidance
    raise SystemExit(
        "Missing maintenance dependency. Run: python3 -m pip install -r requirements-maintenance.txt"
    ) from exc


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REPORT = ROOT / ".maintenance-output" / "maintenance-report.json"


def normalized(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", value.replace("+", " plus ").casefold()).strip()


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command_step(name: str, command: list[str], *, required: bool = True) -> dict[str, Any]:
    completed = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
    output = (completed.stdout + completed.stderr)[-16000:]
    return {
        "name": name,
        "command": command,
        "required": required,
        "returncode": completed.returncode,
        "status": "pass" if completed.returncode == 0 else ("fail" if required else "review"),
        "output": output,
    }


def schema_and_invariants(metadata: dict[str, Any]) -> dict[str, Any]:
    data_path = ROOT / metadata["data_file"]
    schema_path = ROOT / metadata["schema_file"]
    records = json.loads(data_path.read_text(encoding="utf-8"))
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    failures: list[str] = []
    warnings: list[str] = []

    validator = Draft202012Validator(schema, format_checker=FormatChecker())
    for error in sorted(validator.iter_errors(records), key=lambda item: list(item.absolute_path)):
        locator = "/".join(str(part) for part in error.absolute_path) or "catalog"
        failures.append(f"{locator}: {error.message}")

    under_review_ids: set[str] = set()
    under_review_file = metadata.get("under_review_file")
    under_review_schema_file = metadata.get("under_review_schema_file")
    if under_review_file or under_review_schema_file:
        if not under_review_file or not under_review_schema_file:
            failures.append("under-review metadata requires both file and schema file")
        else:
            register_path = ROOT / under_review_file
            register_schema_path = ROOT / under_review_schema_file
            if not register_path.is_file() or not register_schema_path.is_file():
                failures.append("under-review register or schema file is missing")
            else:
                register = json.loads(register_path.read_text(encoding="utf-8"))
                register_schema = json.loads(register_schema_path.read_text(encoding="utf-8"))
                registry = Registry().with_resource(schema["$id"], Resource.from_contents(schema))
                review_validator = Draft202012Validator(
                    register_schema,
                    registry=registry,
                    format_checker=FormatChecker(),
                )
                for error in sorted(review_validator.iter_errors(register), key=lambda item: list(item.absolute_path)):
                    locator = "/".join(str(part) for part in error.absolute_path) or "under-review register"
                    failures.append(f"{under_review_file} {locator}: {error.message}")
                entries = register.get("entries", [])
                if register.get("record_count") != len(entries):
                    failures.append("under-review record_count does not match entries")
                public_ids = {record.get("id") for record in records}
                for entry in entries:
                    record = entry.get("record", {})
                    record_id = record.get("id")
                    if record_id in public_ids:
                        failures.append(f"{record_id}: appears in both public and under-review data")
                    if record_id in under_review_ids:
                        failures.append(f"{record_id}: duplicate under-review stable ID")
                    under_review_ids.add(record_id)
                    if record.get("audit_state") != "hold":
                        failures.append(f"{record_id}: under-review record must retain audit_state=hold")

    identities: dict[str, tuple[str, str]] = {}
    for index, record in enumerate(records):
        record_id = str(record.get("id", f"index-{index}"))
        values = [("name", record.get("name", "")), ("current_name", record.get("current_name", ""))]
        values.extend((f"aliases[{alias_index}]", alias) for alias_index, alias in enumerate(record.get("aliases", [])))
        local: set[str] = set()
        for field, value in values:
            if not value:
                continue
            key = normalized(str(value))
            if key in local:
                continue
            local.add(key)
            if key in identities and identities[key][0] != record_id:
                other_id, other_field = identities[key]
                failures.append(f"{record_id}.{field}: identity collides with {other_id}.{other_field}")
            else:
                identities[key] = (record_id, field)

        parsed: dict[str, date] = {}
        for field in ("date_added", "date_modified", "verified"):
            value = record.get(field)
            if not value:
                continue
            try:
                parsed[field] = date.fromisoformat(value)
            except (TypeError, ValueError):
                failures.append(f"{record_id}.{field}: invalid calendar date {value!r}")
        if parsed.get("date_modified") and parsed.get("date_added") and parsed["date_modified"] < parsed["date_added"]:
            failures.append(f"{record_id}: date_modified precedes date_added")
        if parsed.get("verified") and parsed.get("date_added") and parsed["verified"] < parsed["date_added"]:
            failures.append(f"{record_id}: verified precedes date_added")

    baseline_commit = str(metadata.get("baseline_commit") or "")
    baseline_url = str(metadata.get("baseline_commit_url") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", baseline_commit) or not baseline_url.endswith(baseline_commit):
        failures.append("baseline provenance must contain one matching full Git SHA and HTTPS commit URL")
    if metadata.get("release_ref") is None:
        warnings.append("release_ref is intentionally null in preview; a human-created tag/release URL is required for release")

    return {
        "name": "full-schema-and-invariants",
        "status": "fail" if failures else "pass",
        "records": len(records),
        "failures": failures,
        "warnings": warnings,
        "under_review_records": len(under_review_ids),
    }


ATTENTION_SECTIONS = (
    ("gone", "Gone (HTTP 404 or 410)"),
    ("server_error", "Other error answers (for example HTTP 400 or 405)"),
    ("unanswered", "Did not answer, or the server reported its own failure (HTTP 5xx), also on the second pass"),
    ("not_public", "No longer public on Hugging Face (deleted or made private)"),
    ("moved", "Moved on Hugging Face (the record still cites the old address)"),
    ("doi_unconfirmed", "DOI not found at doi.org"),
)
ATTENTION_LINES_PER_SECTION = 60


def summarize_link_rows(rows: list[dict[str, str]], *, tolerate_unanswered: bool = False) -> dict[str, Any]:
    """Turn audit rows into a gate status plus the list of links a person should look at.

    404/410 fails. Any other error answer asks for review. So does an address that
    never answered or whose server reported its own failure (HTTP 5xx), unless the
    scheduled job passed --tolerate-unanswered: then those are listed for attention
    but do not decide the verdict.
    """
    counts: dict[str, int] = {}
    examples: dict[str, list[str]] = {}
    attention: dict[str, list[dict[str, str]]] = {key: [] for key, _title in ATTENTION_SECTIONS}
    seen: set[tuple[str, str]] = set()
    soft = 0          # rows with no answer or an HTTP 5xx
    hard_errors = 0   # rows with any other error answer
    for row in rows:
        outcome = row["outcome"]
        counts[outcome] = counts.get(outcome, 0) + 1
        examples.setdefault(outcome, [])
        if row["url"] not in examples[outcome] and len(examples[outcome]) < 10:
            examples[outcome].append(row["url"])
        note = row.get("note") or ""
        server_failure = outcome == "http_error" and str(row.get("http_status") or "").startswith("5")
        if outcome == "network_error" or server_failure:
            soft += 1
        elif outcome == "http_error":
            hard_errors += 1
        if outcome == "missing":
            section = "gone"
        elif outcome == "network_error" or server_failure:
            section = "unanswered"
        elif outcome == "http_error":
            section = "server_error"
        elif note.startswith("not public:"):
            section = "not_public"
        elif note.startswith("moved:"):
            section = "moved"
        elif "did not confirm the DOI (404)" in note:
            section = "doi_unconfirmed"
        else:
            continue
        if (section, row["url"]) in seen:
            continue
        seen.add((section, row["url"]))
        attention[section].append({
            "record_name": row.get("record_name", ""),
            "field": row.get("field", ""),
            "url": row["url"],
            "detail": note or (
                f"HTTP {row['http_status']}" if row.get("http_status") else (row.get("error") or "").rsplit(": ", 1)[-1]
            ),
        })
    if counts.get("missing"):
        status = "fail"
    elif hard_errors:
        status = "review"
    elif soft and not tolerate_unanswered:
        status = "review"
    else:
        status = "pass"
    return {
        "status": status,
        "counts": counts,
        "examples": examples,
        "attention": attention,
        "unanswered_tolerated": bool(tolerate_unanswered and soft),
    }


def attention_markdown(profile: str, summary: dict[str, Any]) -> str:
    """Issue text for the scheduled job; empty when no link needs a person."""
    attention = summary["attention"]
    if not any(attention.values()):
        return ""
    lines = [
        f"## Weekly link check, {date.today().isoformat()} ({profile})",
        "",
        f"Link gate: **{summary['status']}**. Row counts by outcome: "
        + ", ".join(f"{key} {value}" for key, value in sorted(summary["counts"].items()))
        + ".",
    ]
    if summary.get("unanswered_tolerated"):
        lines.append("Addresses that did not answer or had a server failure are listed below; on their own they do not turn the run red.")
    for key, title in ATTENTION_SECTIONS:
        entries = attention[key]
        if not entries:
            continue
        lines += ["", f"### {title}: {len(entries)}"]
        for entry in entries[:ATTENTION_LINES_PER_SECTION]:
            detail = f" ({entry['detail']})" if entry["detail"] else ""
            lines.append(f"- {entry['record_name']}, `{entry['field']}`: <{entry['url']}>{detail}")
        if len(entries) > ATTENTION_LINES_PER_SECTION:
            lines.append(f"- and {len(entries) - ATTENTION_LINES_PER_SECTION} more in the run's link-audit.tsv")
    return "\n".join(lines) + "\n"


def link_result(report_dir: Path, profile: str, *, tolerate_unanswered: bool = False) -> dict[str, Any]:
    output = report_dir / "link-audit.tsv"
    attention_path = report_dir / "link-attention.md"
    attention_path.unlink(missing_ok=True)
    step = command_step(
        "live-link-audit",
        [sys.executable, "scripts/audit_links.py", "--workers", "24", "--timeout", "20", "--output", str(output)],
    )
    if step["returncode"] != 0 or not output.is_file():
        return step
    with output.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    summary = summarize_link_rows(rows, tolerate_unanswered=tolerate_unanswered)
    attention_path.write_text(attention_markdown(profile, summary), encoding="utf-8")
    step.update(
        status=summary["status"],
        counts=summary["counts"],
        examples=summary["examples"],
        attention={key: len(value) for key, value in summary["attention"].items()},
        unanswered_tolerated=summary["unanswered_tolerated"],
        artifact=str(output.relative_to(ROOT)),
        attention_artifact=str(attention_path.relative_to(ROOT)),
    )
    return step


def git_context() -> dict[str, Any]:
    def read(command: list[str]) -> str:
        completed = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
        return completed.stdout.strip() if completed.returncode == 0 else ""

    return {
        "commit": read(["git", "rev-parse", "HEAD"]),
        "branch": read(["git", "branch", "--show-current"]),
        "dirty": bool(read(["git", "status", "--porcelain"])),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("quick", "full", "release"), default="quick")
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    parser.add_argument("--skip-links", action="store_true", help="Skip live links in full/release mode (for isolated simulation only).")
    parser.add_argument("--check-only", action="store_true", help="Validate current distributions without rebuilding them.")
    parser.add_argument(
        "--tolerate-unanswered",
        action="store_true",
        help="Scheduled link job only: list addresses that never answered or had a server failure (HTTP 5xx) without letting them decide the verdict.",
    )
    args = parser.parse_args()
    if args.tolerate_unanswered and args.mode == "release":
        parser.error("--tolerate-unanswered is for the scheduled link job; the release gate keeps the strict verdict")

    metadata = json.loads((ROOT / "resource_metadata.json").read_text(encoding="utf-8"))
    canonical = ROOT / metadata["data_file"]
    before_hash = sha256(canonical)
    report_path = args.report if args.report.is_absolute() else ROOT / args.report
    report_path.parent.mkdir(parents=True, exist_ok=True)
    steps: list[dict[str, Any]] = []

    if not args.check_only:
        build_command = [sys.executable, "build.py"] + (["--release"] if args.mode == "release" else [])
        steps.append(command_step("deterministic-build-and-validator", build_command))
    else:
        validate_command = [sys.executable, "validate_catalog.py"] + (["--release"] if args.mode == "release" else [])
        steps.append(command_step("validator-without-rebuild", validate_command))

    steps.append(schema_and_invariants(metadata))
    after_hash = sha256(canonical)
    steps.append({
        "name": "canonical-data-immutability",
        "status": "pass" if before_hash == after_hash else "fail",
        "before": before_hash,
        "after": after_hash,
    })
    steps.append(command_step("git-diff-check", ["git", "diff", "--check"]))

    if args.mode in {"full", "release"} and not args.skip_links:
        steps.append(link_result(
            report_path.parent,
            metadata["profile"],
            tolerate_unanswered=args.tolerate_unanswered,
        ))

    if any(step["status"] == "fail" for step in steps):
        verdict = "fail"
        exit_code = 1
    elif any(step["status"] == "review" for step in steps):
        verdict = "review_required"
        exit_code = 2
    else:
        verdict = "pass"
        exit_code = 0

    report = {
        "schema_version": "1.0.0",
        "generated_at": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "profile": metadata["profile"],
        "mode": args.mode,
        "check_only": args.check_only,
        "git": git_context(),
        "verdict": verdict,
        "steps": steps,
        "publication_authorized": False,
    }
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"MAINTENANCE {verdict.upper()} profile={metadata['profile']} mode={args.mode}")
    for step in steps:
        print(f"{step['status'].upper():>6}  {step['name']}")
    print(f"report: {report_path}")
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
