---
id: citation-collect
service: citation-apis
trigger: { verdict: [probe-failed] }
risk: low
action_command: "cd projects/perturb-seq-eval && python scripts/peer_review/citations.py collect --month <YYYY-MM> --dry-run"
rollback_command: "git revert <entry-commit>"
---
## Trigger

The `citation-apis` probe (`agency.yaml` `resources.probes.citation-apis`) fails: one of OpenAlex, DataCite,
OpenCitations or Crossref did not answer within 20 seconds. This workstream runs no service; its one recurring
operation is the monthly citation entry (R8), made on or after each month's last day (PLAN 2.3 and 5.2). A failed
probe means the next entry would record those sources `not read`.

## Diagnosis

Read-only. Run the action command (a dry run: it reads every source and writes nothing) and note which sources
print `not read`. Semantic Scholar answers HTTP 429 without a key and is logged `not read` when it does (approvals
row 13); that alone is expected, not a fault. Re-run the probe command from `agency.yaml` to see whether the
failure persists. Then `python scripts/peer_review/check.py citations` shows whether a month is already missing.

## Action

Nothing is retried by hand beyond the collector's own three tries. When the month's last day has come, make the
entry with `citations.py collect --month <YYYY-MM>`: a source that still fails is written `not read`, which T8.2
accepts, and the command exits 0. Before the last day, wait; an early entry fails T8.2 unless it is the delivery
month's `--partial` one. Commit the entry, then `check.py citations` must exit 0. A source down for a whole month
is recorded `not read` for that month and is not back-filled.

## Rollback

The only write is the appended entry in `paper/peer_review/citations.yaml`, in its own commit. If it is wrong
(a wrong month, or written before the month's last day), revert that commit and collect again on or after the
last day. `citations.py` refuses a second full entry for a month (it replaces only a partial one), so a
correction goes through the revert.
