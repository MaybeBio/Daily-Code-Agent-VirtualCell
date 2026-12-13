# Findings

One file per finding. A finding is a claim plus the script that checks it.

Rules, so that this folder stays trustworthy:

1. **Every finding names its script.** If no script produces it, it is a note for `LOG.md`, not a finding.
2. **Every finding names the model revision and dataset** it was measured on. Results do not generalise
   by default.
3. **Every finding carries its uncertainty.** A point estimate with no interval is not a finding.
4. **Findings are not deleted.** A finding that turns out to be wrong gets a `RETRACTED` banner at the
   top, the reason, and a link to what replaced it. Retractions stay visible — they are evidence the
   process works.
5. **Preregistered or exploratory** is stated in the header of every file. Both are legitimate; confusing
   them is not.

See `TEMPLATE.md`.
