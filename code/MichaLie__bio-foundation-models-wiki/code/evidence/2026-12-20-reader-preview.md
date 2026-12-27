# Biological Foundation Models reader review · 20 December 2026

This note describes the local preview that preceded the [2.5.1 release and reference corrections](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/RELEASE_2026-12-20.md). OpenAI Codex prepared the preview at [aad2a26](https://github.com/MichaLie/bio-foundation-models-wiki/commit/aad2a26854694613b956104e4782b2d107b36de5) with the unchanged [2.5.0 catalogue](https://github.com/MichaLie/bio-foundation-models-wiki/releases/tag/v2.5.0). The hashes, counts and source warnings below describe that snapshot.

## Which records appear

The [catalogue](https://github.com/MichaLie/bio-foundation-models-wiki/blob/aad2a26854694613b956104e4782b2d107b36de5/models_final.json) contains 517 model entries, 31 platforms and 53 benchmarks or datasets. The [review register](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/records_under_review.json) contains 110 candidates. Neither file changed. Their respective SHA-256 digests are `ddb3118f216209186e6d1a6c55b54960fb57b20740304ca812fdb48c392b8b4d` and `8bcc2965b2766b7c2b2e8f965d88b176fb3fbf31c944d368359f8c48f35ede72`.

The reader uses names, aliases and IDs to distinguish a precise result from other mentions. Short titles and family names are lookup hints. Only published records enter the table or its counts. A register match shows a separate notice with the candidate’s name, ID, reason class, date and a link to the register. The lookup excludes held descriptions, model links and recommendations.

The Virtual Cell Challenge example makes an edition boundary visible. The 2025 data qualify for the catalogue and the 2026 data remain under review. The [December discovery audit](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/DISCOVERY_AUDIT_2026-12-04.md) documents this decision. The edition shortcuts live in [the reader configuration](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/reader_links.json) and leave catalogue aliases unchanged.

The 21 existing task groups now use 101 references to 98 distinct published IDs. Each task shows the full set of examples together. The original chooser included Protriever, DRfold and Uni-Mol Docking V2. All three are held. Searching their names leads to a review notice. The chooser excludes them.

## What access means

The previous download filter selected 471 records, including 31 benchmarks or datasets and 16 platforms. It could also treat a negative statement about weights as evidence of availability.

The new **Code + weights** choice covers only model records with the brief status “Open code + weights” or “Public code + weights”, allowing the standard non-commercial qualification. This gives 162 matches. Of those, 22 carry a non-commercial flag. Longer statements often describe item-specific terms. They remain accessible through the original text, including in **Detailed terms**. Every expanded row shows the full recorded status.

This is a conservative wording filter. It cannot establish that files are downloadable, describe every possible condition or grant reuse rights. The other access labels group leading phrases. A resource link may lead to documentation or data. No model was run and no model weights were retrieved for evaluation.

## Source check

The separate reachability audit covered 4,529 occurrences of 2,540 distinct URLs for published records. It initially found 2,436 reachable addresses, 98 restricted addresses, five server errors and one network error. The automatic verdict called for review. The audit sometimes used a provider’s metadata service or a DOI registration. At this stage the [previous link audit](https://github.com/MichaLie/bio-foundation-models-wiki/blob/aad2a26854694613b956104e4782b2d107b36de5/evidence/link_audit.tsv) was unchanged.

After follow-up checks, 2,499 addresses responded directly or through the audit’s metadata routes. Of the 59 blocked GitHub API requests, separate header checks confirmed 58 and found one missing file. A rate-limited Crossref address and four of five Europe PMC full-text endpoints answered on follow-up. The remaining 38 restricted addresses all point to papers. Crossref and Europe PMC metadata matched their identifiers or journal citations. These pages remain unconfirmed for direct access.

| Record | Finding and reader treatment |
| --- | --- |
| ProteinDJ | One supporting file in `sources[8]` returned 404 on two days. The repository and paper answered. The reader retains the historical citation as text. |
| ODesign | The project web server failed certificate validation. The record already mentions this limitation. The reader keeps the address as text and preserves the other links. |
| OmniBioTE | The Europe PMC full-text service returned errors and timed out. Both paper links responded. A dated notice explains the intermittent service. |
| CENO, InstaNovo-FM, xTrimoPGLM | A citation in each record redirects within the same hosting account. Dated notices call attention to the version or name change. |

After reviewing this preview, the maintainer requested the [three source corrections](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/RELEASE_2026-12-20.md). The preview preserved the original verification and modification dates.

## Reader checks

- Chromium, WebKit and Firefox tested both local files and loopback HTTP. Each run opened all 601 published records and all 110 reserved ID notices. It checked 1,601 published identity searches, 298 register searches, 154 short or family labels, 277 filter combinations, 10 year options, five sortable columns, 21 example sets and 20 viewport widths.
- Additional checks covered keyboard navigation, emulated touch, JavaScript-disabled fallbacks, direct links in both HTML copies and 28 automated accessibility scans. Gradient contrast was checked at both end colours. These checks do not replace testing with assistive technology or physical devices.
- All six collection navigation links and 11 record links were followed on the live sites. Three benchmark entries match publications. The Open Problems article uses a journal address here and a DOI on the reading page. The ProteinGym paper uses equivalent NeurIPS proceedings hosts. For the Virtual Cell Challenge, the 2025 reading page cites the same DOI. The two scChat entries share the same repository. The STORM link explicitly points out a different tool. The worked example and replicate check are teaching resources.

See [the reader test instructions](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/maintenance/README.md#checking-the-interactive-reader). This preview preserved the data, release reference, licence decisions, schemas, JSON-LD, register, Markdown distributions and verification dates.
