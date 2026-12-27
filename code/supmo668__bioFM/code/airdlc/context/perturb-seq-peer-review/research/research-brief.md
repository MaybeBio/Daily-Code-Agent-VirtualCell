# Research brief: perturb-seq-peer-review

Three questions, each investigated by one researcher on 2026-12-15. The detail and every quoted source are in
`q1-peer-reviewed-venues.md`, `q2-preprint-path.md` and `q3-citation-tracking.md` beside this file. A fact marked
"not read" there is not claimed here.

## Findings

### Peer-reviewed venues (q1)

Twelve venues were assessed; none shows a predatory signal. Ranked top five, with the deciding fact:

| Rank | Venue | Type | Fee | Deciding fact |
|---|---|---|---|---|
| 1 | TMLR (Transactions on Machine Learning Research) | journal, rolling | none | judges whether claims are supported by evidence; novelty is not required; preprints allowed; CC BY 4.0 |
| 2 | ICML 2027 | conference proceedings (PMLR) | registration (price not found) | has a "Negative Results" contribution type; abstract due 2027-01-14, paper due 2027-01-22 |
| 3 | PLOS ONE | journal, rolling | USD 2,477 (from DOAJ; fee help exists) | "we consider negative and null results"; PubMed, Scopus, Web of Science |
| 4 | ISMB/ECCB 2027 proceedings (in Bioinformatics) | conference proceedings | USD 1,052 plus in-person registration | deadline 2027-01-14; fit rests on the Perturb-seq testbed, not on the compute-allocation claim |
| 5 | Scientific Reports | journal, rolling | USD 2,850 (from DOAJ) | reviews for validity, not impact; first decision aimed within 45 days |

Next: PeerJ Computer Science (pages not readable), JMLR (free, higher bar), Bioinformatics Advances (USD 2,620).
Excluded with reasons: ACL 2027 (needs a qualified service contributor), ReScience C (replications only), DMLR
(data-centric scope), ICLR 2027 main track (deadline passed), registered-report tracks (results already exist).

### Preprint path (q2)

- arXiv still needs a personal endorser for this author; any established author in the `cs` area can endorse.
- Open without an endorser and with CC BY 4.0: Research Square, Preprints.org, bioRxiv, SSRN. Research Square's own
  pages confirm CC BY 4.0, computational scope, no fee and Google Scholar indexing; a posted preprint is not removed
  without cause.
- Every readable peer-reviewed target allows a prior public preprint.
- The double-blind venues (TMLR, ICML, NeurIPS, ICLR) need a submitted PDF that does not name the author or link to
  the named versions (the Zenodo and Figshare DOIs, the repository, the pre-registration).
- ICML 2027 allows an author with no prior paper at a major ML venue on at most one submission.
- The Zenodo and Figshare records label themselves "preprint" in their own metadata. A server that bars papers
  "already present on other preprint servers" (bioRxiv) may count them.

### Citation records (q3)

- Google Scholar has no API and refuses bulk access. Its robots rules allow one public profile page and disallow
  search and "Cited by" lists. The profile, the "new citations" alert, and a dated PDF of the profile are a person's
  steps.
- Open sources today (2026-12-15): OpenAlex 0 citations (one merged work for all 20 DOIs); DataCite 4 on the concept
  DOI, all four from the author's own Figshare deposits; OpenCitations 0; Semantic Scholar, Crossref and Europe PMC
  hold no record. Usage, not citations: Zenodo 373 views and 353 downloads; Figshare 236 views and 223 downloads.
- DataCite counts per DOI and does not add version DOIs into the concept DOI; OpenAlex merges them.

## Open questions

- What counts as sufficient anonymisation at TMLR and ICML when an identical named CC BY version is public.
- Whether a Zenodo or Figshare record counts as a "preprint server" posting under each venue's rule.
- Whether an alumni e-mail address activates an OpenReview account at once (activation can take up to two weeks).
- ICML and ISMB registration prices; the PLOS fee page; PeerJ, Patterns and Bioinformatics Advances policies.
- Whether Google Scholar counts citations to a manually added profile entry (its help page and the earlier runbook
  disagree).
- No accepted evidence format for citation records in a petition was established.

## Sources

Listed per finding in the three question documents.
