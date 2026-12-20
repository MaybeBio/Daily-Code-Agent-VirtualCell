# Q3: keeping a dated, verifiable record of citation counts (Google Scholar and open sources)

Researcher doc, `/research` phase. Written 2026-12-15. This is knowledge only: no requirements and no design.
All live API calls were made on **2026-12-15 between 13:41 and 13:49 UTC** with the header
`User-Agent: generic-research-client/1.0`, no `mailto`, no key, and no personal details. Documentation was
read on 2026-12-15 unless a different date is given. Some pages were read through a fetch tool that can paraphrase.
Where a quote matters, it was re-checked against the raw HTML with `curl` (marked "raw").

Prior work, not redone here: `projects/perturb-seq-eval/paper/SUBMISSION.md` Part 5 and Part 7.0. Zenodo states
that Google Scholar does not index Zenodo. The paper's existing Scholar entry was added by hand, and Part 5 calls it
"profile-only".

---

## Findings

### 0. Short answer

- **Google Scholar has no API.** Google's own pages say so. A dated Scholar record has to be made by a person:
  save the public profile page as a PDF or screenshot, keep the "new citations" alert emails, and use the CSV
  export. Scholar's robots.txt **allows** single public profile pages (`/citations?user=`) and **disallows**
  search (`/scholar`), paging (`cstart=`) and the other `/citations?` views. Google's Terms of Service forbid
  automated access "in violation of" robots.txt. A third-party archive, such as the Internet Archive Wayback
  Machine, can also hold a dated copy of a public profile.
- **Today the paper has 0 independent citations in every open source that knows it.** DataCite reports 4 for the
  concept DOI, but all 4 are the author's own Figshare deposits pointing back at Zenodo (detail in 2.2).
  Semantic Scholar and Europe PMC do not have the paper. Crossref does not hold these DOIs, because they are
  DataCite DOIs.
- **The best open source for a dated, checkable record is OpenAlex.** It is keyless and CC0, and it merges all 10
  Zenodo DOIs and 10 Figshare DOIs into one Work (`W7155360515`). DataCite is useful for raw events. Zenodo and
  Figshare statistics count usage, not citations.

### 1. Google Scholar

#### 1.1 What Google offers officially

From *Google Scholar Profiles* help, <https://scholar.google.com/intl/en/scholar/citations.html> (raw):

- Metrics update by themselves: "your citation metrics are computed and updated automatically as Google Scholar
  finds new citations to your work on the web." Also: "Your citation metrics and citation graph will be
  automatically updated whenever Google Scholar is updated." The article-update setting "does not control the
  updates to your "Cited by" counts and citation metrics - those are always updated to reflect the current state
  of the web."
- **Alerts for the whole profile:** "Click the "Follow" button next to your name, check the "New citations to my
  articles" box, and click "Done". We'll then email you when newly published articles cite any of the works in
  your profile."
- **Alerts for one article:** "Click the "Cited by" number for your article and then click the envelope icon in
  the left sidebar."
- **Export:** "click the "Export" button. Follow the prompts to download a BibTeX, EndNote, RefMan, or CSV file."
- **Visibility:** "Your profile is private and visible only to you until and unless you make your profile
  public." To appear in Scholar search results, a profile also needs "a verified email address at your
  university … (non-institutional email addresses, such as gmail.com … are not suitable for this purpose)".
- **Profile URL format:** `https://scholar.google.com/citations?user=ID&hl=en`. "The link only works if the
  profile is public".
- **Counts can be estimates:** "The ∗ indicates that the "Cited by" count includes citations that might not match
  this article. It is an estimate made automatically by a computer program."
- **Merging:** "Your citation metrics will automatically update to count the versions you've merged as a single
  article". A crossed-out count means Scholar treats the article as the same as another article in the profile.
- **Manually added articles:** "Keep in mind that citations to manually added articles may not appear in your
  profile for a few days." This reads as if manually added articles *can* collect citations. SUBMISSION.md
  Part 5 says the opposite ("accrues no citations"). The two statements conflict (see Open questions).
- **Self-upload:** The help page also describes uploading a PDF of an article from the profile: "It will also be
  eligible for inclusion in the Google Scholar index." This was not tested for this paper.

From *Google Scholar Search Help*, <https://scholar.google.com/intl/en/scholar/help.html> (raw):

- **Automated access:** "I wrote a program to download lots of search results, but you blocked my computer …
  Can you raise the limit? Err, no, please respect our robots.txt when you access Google Scholar using automated
  software."
- **Bulk access:** "How do I get bulk access to records in Google Scholar? Sorry, we're unable to provide bulk
  access."
- **Alert timing:** "We send the alerts right after we add new papers to Google Scholar. This usually happens
  several times a week".
- **Counts can fall:** "If your citation counts have gone down, chances are that either your paper or papers that
  cite it have either disappeared from the web entirely, or have become unavailable to our search robots".

**No API.** None of the Scholar pages read mentions an API, and the help page refuses bulk access. "No official
API" therefore rests on Google's own pages: the refusal of bulk access, the robots.txt instruction, and no API
being documented anywhere. No page explicitly says "there is no API". The absence was confirmed, not a
positive statement.

#### 1.2 Robots rules and Terms of Service

`https://scholar.google.com/robots.txt`, fetched 2026-12-15 (relevant lines, `User-agent: *`):

```
Disallow: /search
Disallow: /scholar
Disallow: /citations?
Allow: /citations?user=
Disallow: /citations?*cstart=
Disallow: /citations?user=*%40
Disallow: /citations?user=*@
```

- A public profile page `/citations?user=ID[&hl=en]` is **allowed**. Under Google's longest-match rule, the more
  specific `Allow` beats `Disallow: /citations?`.
- Paging through a long profile (`cstart=`) is **disallowed**. So are Scholar search (`/scholar`) and the other
  `/citations?` views. That includes the per-article "Cited by" list, which is served under `/scholar?cites=`.

Google Terms of Service, "Effective July 30, 2026", <https://policies.google.com/terms?hl=en-US> (raw). Among the
prohibited uses: "using automated means to access content from any of our services in violation of the
machine-readable instructions on our web pages (for example, robots.txt files that disallow crawling, training,
or other activities)". Google may also disable an account for "scraping content that doesn't belong to you".

#### 1.3 Person vs agent (what the documents permit)

| Action | Person | Agent / automation |
|---|---|---|
| Create profile, verify email, make it public, turn on "Follow → New citations" alerts | yes, by hand (Google sign-in) | no documented interface |
| Merge entries, add articles, CSV export | yes, by hand | no documented interface |
| Save a dated PDF or screenshot of the public profile | yes (browser print or save; the date is whatever the person records) | — |
| Fetch the single public profile page `/citations?user=ID` | — | **not disallowed by robots.txt**. Google may still block clients, and the Scholar help asks automated software to "respect our robots.txt" |
| Fetch Scholar search, "Cited by" lists, or profile paging (`cstart=`) | — | **disallowed by robots.txt**. Doing this by automated means is a prohibited use under the ToS |
| Ask the Wayback Machine to capture the public profile URL | yes (Save Page Now) | technically possible (not tested; see 1.4) |

#### 1.4 Third-party timestamping of a Scholar profile (observed, not a Google feature)

The Wayback availability API returned a 2026-12-13 capture of a well-known public Scholar profile:
`GET https://archive.org/wayback/available?url=scholar.google.com/citations?user=JicYPdAAAAAJ` gave
`"timestamp": "20261213221133", "status": "200"`. So the Wayback Machine does capture public Scholar profile pages.
Whether Save Page Now succeeds on demand for a given profile was **not tested**: the CDX endpoint returned
"Temporarily Offline" on 2026-12-15. The Internet Archive's terms were **not read; no claim**.

#### 1.5 State of this paper on Scholar

**Not measured.** The profile ID is not known to this researcher, and the agent did not query Scholar search
(robots-disallowed). Per SUBMISSION.md 7.0, there is no crawled Scholar record of the paper. The only entry is the
manual profile entry.

### 2. Open, API-accessible sources

#### 2.1 Today's counts (2026-12-15, 13:41–13:49 UTC)

| Source | Exact request | Result |
|---|---|---|
| **OpenAlex** | `GET https://api.openalex.org/works/doi:10.5281/zenodo.19716140` (same result for `doi:10.5281/zenodo.24519260` and `doi:10.6084/m9.figshare.32086920`) | HTTP 200. One Work, `https://openalex.org/W7155360515`, type `preprint`, `publication_date` 2026-04-23, **`cited_by_count: 0`**, `counts_by_year: []`, `updated_date` 2026-12-11T08:11:17. 20 locations: concept + 9 Zenodo version DOIs, and Figshare base + v1–v9 |
| OpenAlex (citing works) | `GET https://api.openalex.org/works?filter=cites:W7155360515` | `meta.count: 0` |
| OpenAlex (author) | `GET https://api.openalex.org/authors/orcid:0009-0009-5233-3142` | `A5134415329`, display name "Mangyin Mo", `works_count 1`, `cited_by_count 0`, updated 2026-11-29 |
| **DataCite** | `GET https://api.datacite.org/dois/10.5281/zenodo.19716140` (concept) | **`citationCount: 4`**, `citationsOverTime: [{year 2026, total 5}]` (the two do not agree), `viewCount 0`, `downloadCount 0`. The 4 citing DOIs are `10.6084/m9.figshare.32086920`, `.v3`, `.v4`, `.v5`, all the author's own deposits |
| DataCite | `GET https://api.datacite.org/dois/10.5281/zenodo.24519260` (v0.6.3) | `citationCount 0` |
| DataCite | `GET https://api.datacite.org/dois/10.6084/m9.figshare.32086920` | `citationCount 0`, `referenceCount 3` |
| DataCite events | `GET https://api.datacite.org/events?obj-id=https://doi.org/10.5281/zenodo.19716140&page[size]=100` | `total 14`: 10 `is-version-of` (Zenodo versions; `source-id datacite-related`) and 4 `references` from Figshare base/v3/v4/v5 (`source-id datacite-url`, 2026-04-25 to 2026-05-07). Event licence field: CC0 1.0 |
| **OpenCitations** | `GET https://api.opencitations.net/index/v2/citation-count/doi:10.5281/zenodo.19716140` (also `…24519260`, `doi:10.6084/m9.figshare.32086920`) | `[{"count": "0"}]` for all three. The older `opencitations.net/index/api/v2/...` path returns HTTP 301 to this host |
| **Crossref** | `GET https://api.crossref.org/works/10.5281/zenodo.19716140` (also `…24519260`) | HTTP 404 "Resource not found". These are DataCite DOIs, not Crossref DOIs |
| **Semantic Scholar** | `GET https://api.semanticscholar.org/graph/v1/paper/DOI:10.5281/zenodo.19716140?fields=title,citationCount,externalIds` (also `…24519260`, `DOI:10.6084/m9.figshare.32086920`) | HTTP 404 "Paper … not found" |
| Semantic Scholar | `GET …/graph/v1/author/search?query=Mang-yin%20Mo` and `query=Mangyin%20Mo` | `total 0` |
| Semantic Scholar | `GET …/graph/v1/paper/search?query=…` and `…/paper/search/match?query=…` (title) | HTTP 429 on 4 tries, 20 s apart (shared keyless pool). **Not established** whether S2 holds the paper under its title |
| **Europe PMC** | `GET https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.5281/zenodo.24519260%22&format=json` (also the concept DOI, and a title phrase query) | `hitCount 0` for all |
| **Zenodo stats** | `GET https://zenodo.org/api/records/24519260` (`/api/records/19716140` returns 302 to it) | `stats`: all versions `views 373` (unique 362), `downloads 353` (unique 342); this version `views 58`, `downloads 46` (unique 58 / 46). No citation field in the API response |
| **Figshare stats** | `GET https://stats.figshare.com/total/article/32086920`; also `/total/views/…`, `/total/downloads/…`, `/total/shares/…` | `{"views": 236, "downloads": 223, "shares": 0, "cites": 0}` |
| Figshare article | `GET https://api.figshare.com/v2/articles/32086920` | latest is v9, `10.6084/m9.figshare.32086920.v9`, published 2026-11-25 |
| **ORCID** | `GET https://pub.orcid.org/v3.0/0009-0009-5233-3142/works` (`Accept: application/json`) | 1 work group grouping 15 DOIs (Zenodo concept + versions, Figshare base + versions) and a Figshare source-work-id. The first work-summary carries an older title, "Agent Confidence Entropy as an Empirical Difficulty Oracle for Multi-A…". ORCID holds no citation counts |

**How to read the DataCite 4.** DataCite counts `References`/`Cites`/`IsSupplementTo` (and their inverses) from
any DOI as a citation. The author's own Figshare deposits record `References → 10.5281/zenodo.19716140`. So the
4 are links between copies of the same work, not independent citations. They would not survive scrutiny as
evidence.

#### 2.2 Each source: endpoint, key, limits, licence, counting, update speed

**OpenAlex.** Docs: <https://help.openalex.org/how-to-use-the-api/rate-limits-and-authentication>, "Last updated
December 12, 2026".
- Key: you can "make basic queries with no key at all". A free key is needed for cursor paging and gives a bigger
  budget.
- Daily budget: no key gets $0.10/day per network (one IPv4 address or IPv6 /64). A free key gets $1/day
  (1 credit = $0.0001).
- Speed: 10 req/s without a key, 30 with a free key. Singleton lookups cost $0, list requests $0.0001, searches
  $0.001. The page notes the limit was 100 req/s for every caller until 27 June 2026, so older docs are out of
  date.
- Licence: "the data is CC0".
- Live response headers matched the docs: `x-ratelimit-limit-usd: 0.1`, `x-ratelimit-cost-usd: 0` for a
  singleton lookup.
- Counting: `cited_by_count` and `counts_by_year` per Work. Version merging was observed (see 3).
- Update speed: not stated on the page read. The Work's `updated_date` was 2026-12-11.

**Crossref.** Docs: <https://www.crossref.org/documentation/retrieve-metadata/rest-api/access-and-authentication/>,
"Last updated: 2025-October-16".
- Pools: Public needs "No authentication or identification": 5 req/s for DOI lookup, 1 for queries,
  concurrency 1. Polite (mailto) gets 10/3. Plus (paid key) gets 150.
- Cited-by: <https://www.crossref.org/documentation/cited-by/>. "The number of citations each work receives is
  visible to anyone through our public APIs" as `is-referenced-by-count`. However, "To retrieve the full list of
  citations you need be a member using Cited-by."
- Coverage: only Crossref-registered works. Not usable for the Zenodo or Figshare DOIs (live 404). It would apply
  to a future journal DOI, or a Crossref-registered preprint DOI such as Research Square's.
- Licence and update speed: not read on these pages; no claim.

**DataCite.** Docs: <https://support.datacite.org/docs/consuming-citations-and-references> and
<https://support.datacite.org/docs/rate-limit>.
- What counts: citation relation types IsCitedBy, IsReferencedBy, IsSupplementTo (and the inverses Cites,
  References, IsSupplementedBy). "When multiple relationTypes are used that have the same interpretation, they
  are not counted more than once". Only DOI-to-DOI links count.
- Crossref import: "Data citation events are also imported from the Crossref data citation endpoint", but these
  "only include links between scholarly literature and datasets".
- Limits: 500 requests per 5 minutes per IP with no identification, 1000 with an email in the User-Agent, 3000
  with authorisation.
- Licence: the API docs read give none. Individual events carry CC0 1.0.
- Version relations: whether they count was not stated. Observed: they are listed as events but did not raise
  `citationCount`.

**Semantic Scholar.** Docs: <https://www.semanticscholar.org/product/api>.
- Limits: the keyless public endpoints are "rate-limited to 1000 requests per second shared among all
  unauthenticated users". In practice this returned 429 today. A key is free by request, with an introductory
  "1 RPS on all endpoints".
- Licence: API License Agreement, "Last updated: May 17, 2023" (<https://www.semanticscholar.org/product/api/license>).
  It requires attribution to "Semantic Scholar". The data itself is governed by the licences that accompany it,
  "such as" CC BY-NC or ODC-BY.
- Counting: from the FAQ (<https://www.semanticscholar.org/faq>), S2 "automatically identifies citing papers for
  each publication based on the data available in our corpus". New content is added daily, and the datasets are
  "updated monthly".
- Paper version merging: not documented in the pages read.

**OpenCitations Index.** Docs: <https://api.opencitations.net/index/v2>.
- citation-count "retrieves the number of incoming citations to the bibliographic entity".
- Access token "encouraged" but not required. "API calls are rate-limited to 180 requests/minute per IP address."
- Sources, per the download page (<https://download.opencitations.net/>): the July 2026 release (2026-07-28)
  "adds the citation data contained in the February 2026 version of Crossref and the August 2025 version of
  JaLC". The DataCite contribution named there is "the DataCite Public Data File of April 2024".
- Update speed: releases lag months behind upstream.
- Data licence: not stated on the pages read; **no claim** (commonly reported as CC0, not verified here).

**Europe PMC.** <https://europepmc.org/RestfulWebService> returned HTTP 403: **not read, no claim** about keys,
limits, licence or the citations endpoint. Observed: the search API works without a key. It returned 0 hits for
this paper. A query for preprints by publisher returned 8 Zenodo items and 7,866 arXiv items, so Europe PMC
carries only selected preprints.

**Zenodo statistics.** Docs: <https://zenodo.org/help/statistics>.
- Definitions: a view is "A user (human or machine) visiting a record, excluding double-clicks and robots". "A
  unique view is defined as one or more visits by a user within a 1-hour time-window".
- Versions: "By default, for a record, we display the aggregated counts of views, downloads and data volume for
  all versions of a record".
- Updated "Once a day". "We comply with the COUNTER Code of Practice."
- These are usage counts, not citations. The statistics page does not mention citations. How (or whether)
  current Zenodo shows citations on a record page is **not established**. Historically, citations came from the
  Asclepias broker (2019 blog post); not verified for today's Zenodo.

**Figshare statistics.** Docs: <https://docs.figshare.com/> (Stats section).
- Totals at `/total/{counter}/{item}/{item_id}`, with counters `views`, `downloads`, `shares`. "No authorization
  is required" for totals.
- General API guidance: "We do not have automatic rate limiting in place", and clients are asked not to exceed
  one request per second.
- The `cites` field returned live is not documented in the parts read. Its source is **not established**. So is
  whether the totals are per version or across all versions.

**ORCID.** Public API terms: <https://info.orcid.org/public-client-terms-of-service/>, "Last updated 23 October
2024".
- "Only an individual with an ORCID iD may obtain Public API Credentials". Use may not be "in connection with any
  revenue-generating product or service". ORCID "reserves the right to rate-limit". It mentions an "Anonymous
  API" without detail.
- Observed: `pub.orcid.org` answered anonymously.
- ORCID records works and identifiers, not citation counts. It is useful as proof of authorship and grouping, not
  of counts.

#### 2.3 Ranked by usefulness for this paper's dated record (today)

1. **OpenAlex.** Keyless, CC0, one merged Work across all 20 DOIs, has a citing-works list
   (`filter=cites:`), and `updated_date` gives a timestamp on the record itself.
2. **DataCite events.** Raw, dated, CC0 events per DOI. Self-references must be filtered out by hand.
3. **OpenCitations.** Independent and per DOI, but months behind (Crossref Feb 2026, DataCite Apr 2024).
4. **Semantic Scholar.** Does not hold the paper today. It becomes relevant after a venue (arXiv) is indexed. A
   free key avoids the 429s.
5. **Crossref.** Only relevant once a Crossref DOI exists (journal, or a Crossref-registered preprint).
6. **Europe PMC.** Does not hold the paper, and its docs were unreadable.
7. **Zenodo and Figshare statistics.** Dated usage counts (views and downloads), not citations.
8. **ORCID.** No counts.

### 3. Versioned DOIs and whether they split counts

- **OpenAlex (observed):** all three input DOIs resolve to the same Work. Its 20 `locations` list every Zenodo and
  Figshare DOI. Citations to any of them count toward one `cited_by_count`. Whether OpenAlex will also merge a
  future arXiv DOI or journal DOI into the same Work is **not established**.
- **DataCite (observed):** counts are per DOI. The concept DOI had 4 and the v0.6.3 DOI had 0. No roll-up from
  version DOIs to the concept DOI is documented, so a citation to a version DOI would not show on the concept
  DOI's count.
- **OpenCitations, Crossref, Semantic Scholar:** each queries per DOI. How each merges versions is not documented
  in the pages read.
- **Zenodo:** each version is "a completely new record with separate metadata, files and persistent identifier"
  (<https://help.zenodo.org/docs/deposit/about-records/>). Usage statistics are aggregated across versions by
  default.
- **Figshare:** a base DOI plus `.vN` DOIs. DataCite and OpenCitations treat these as separate DOIs.
- **ORCID:** groups works that share an identifier. Observed: 1 group, 15 DOIs.
- **Google Scholar:** a person merges versions in the profile ("count the versions you've merged as a single
  article"). After a merge, double counting is shown by a crossed-out count.

### 4. Third-party Scholar scrapers and paid APIs

- **SerpApi** sells a "Google Scholar Author API" (<https://serpapi.com/google-scholar-author-api>). Its sample
  response contains `cited_by.table` (e.g. `"citations": {"all": …, "since_2021": …}`) and a per-year graph.
  Pricing was not on the page read. The page makes no legal statement.
- **Litigation (stated factually; secondary sources except the Google post):**
  - Google announced suit on "Dec 19, 2025" (<https://blog.google/technology/safety-security/serpapi-lawsuit/>),
    alleging SerpApi was "circumventing security measures protecting others' copyrighted content".
  - Case 4:25-cv-10826-YGR, N.D. Cal., under DMCA §1201.
  - Chief Judge Yvonne Gonzalez Rogers dismissed the anti-circumvention claims; reported July 21, 2026
    (Search Engine Journal).
  - The amended complaint was dismissed on November 9, 2026, with leave to amend by November 30
    (Search Engine Roundtable, Nov 10, 2026). The judge "did not rule that SerpApi's scraping is lawful".
  - A second amended complaint was reported filed on December 10, 2026 (PPC Land, Dec 12, 2026). Docket not
    checked.
  - Reddit has a separate suit against SerpApi (reported; not read).
- **What this means factually:** these services fetch Scholar pages that robots.txt disallows (search, "Cited by"
  lists). Google's ToS prohibits a *user* doing that by automated means. Whether a customer of such a service
  carries any legal risk is **not established** by any source read. The litigation is between Google and the
  vendor, and is unresolved.
- Open-source scraper libraries (for example, the Python `scholarly` package) were **not read; no claim**.

### 5. Evidence format for a petition or CV

- **USCIS Policy Manual Vol. 6, Part F, Ch. 5 (NIW)**, "Current as of December 09, 2026", raw
  (<https://www.uscis.gov/policy-manual/volume-6-part-f-chapter-5>). Its list of evidence that may support the
  second Dhanasar prong includes "Documentation demonstrating a strong citation history of the person's work or
  excerpts of published articles showing positive discourse around, or adoption of, the person's work".
- **Ch. 2 (extraordinary ability)**, same date, raw. It mentions evidence "that the total rate of citations to the
  person's body of published work is high relative to others in the field, such as the person has a high
  h-index", and "Documentation that the person's original work was cited at a level indicative of major
  significance in the field".
- **Format:** neither chapter names Google Scholar, a printout, a screenshot, or any database. The accepted
  *format* of citation evidence is **not established** from an authoritative source. The wording also implies
  comparison: "high relative to others in the field".

---

## Open questions

1. **Manual Scholar entries.** Scholar's help says citations to manually added articles "may not appear … for a
   few days", which implies they can count. SUBMISSION.md Part 5 says the manual entry "accrues no citations".
   Which is correct for this profile has not been measured.
2. **Is the DataCite count of 4 usable?** It is made of the author's own Figshare→Zenodo `References` links. Should
   those relations be changed (e.g. to `IsIdenticalTo`/`IsVersionOf`, which may not count as citations), or should
   the count simply be footnoted? Not decided here. Whether changing the relation lowers the count is not tested.
   DataCite's own `citationsOverTime` (5) and `citationCount` (4) also disagree.
3. **Merging across venues.** Will OpenAlex, Semantic Scholar and Scholar merge a future arXiv or journal DOI with
   the Zenodo/Figshare Work, or split the counts? Not established for any source.
4. **Semantic Scholar by title.** Whether S2 holds the paper under its title is unknown. Every title query returned
   429 (keyless).
5. **Figshare `cites`.** Its source is undocumented in the docs read. So is whether Figshare totals are per
   version or across all versions.
6. **Zenodo citations.** Whether current Zenodo shows citations on record pages, and from which source.
7. **Wayback captures.** Whether Save Page Now reliably captures a given public Scholar profile on demand. Not
   tested: the Internet Archive was offline. Its terms were not read.
8. **Agent fetches of the profile page.** Whether an agent's scheduled fetch of the robots-allowed profile page is
   tolerated in practice, or blocked by Google's anti-bot measures. Untested, and depends on the profile ID,
   which this researcher does not have.
9. **Petition format.** What format is accepted for citation evidence (dated printouts, database choice,
   comparative field data). Not established; it needs an immigration attorney or a USCIS/AAO source that this
   researcher did not find.
10. **ORCID title.** The ORCID work group's first summary carries an older title ("Agent Confidence Entropy as an
    Empirical Difficulty Oracle …"). Whether that is the displayed (preferred) version was not checked.
11. **Unread pages.** Europe PMC REST docs (403) and the Search Engine Land ruling article (403).

## Sources

Read 2026-12-15 unless stated. "raw" = text checked from the raw HTML with curl.

**Repository**
- `projects/perturb-seq-eval/paper/SUBMISSION.md`, Parts 5 and 7 (local file).

**Google**
- Google Scholar Profiles help (raw): <https://scholar.google.com/intl/en/scholar/citations.html>
- Google Scholar Search Help (raw): <https://scholar.google.com/intl/en/scholar/help.html>
- Google Scholar robots.txt: <https://scholar.google.com/robots.txt>
- Google Terms of Service, effective July 30, 2026 (raw): <https://policies.google.com/terms?hl=en-US>
- Google blog, SerpApi lawsuit, Dec 19, 2025: <https://blog.google/technology/safety-security/serpapi-lawsuit/>

**Open sources (docs)**
- OpenAlex rate limits and authentication: <https://help.openalex.org/how-to-use-the-api/rate-limits-and-authentication>
- Crossref REST API access: <https://www.crossref.org/documentation/retrieve-metadata/rest-api/access-and-authentication/>
- Crossref Cited-by: <https://www.crossref.org/documentation/cited-by/>
- DataCite citations: <https://support.datacite.org/docs/consuming-citations-and-references>
- DataCite rate limit: <https://support.datacite.org/docs/rate-limit>
- Semantic Scholar API: <https://www.semanticscholar.org/product/api>
- Semantic Scholar API licence: <https://www.semanticscholar.org/product/api/license>
- Semantic Scholar FAQ: <https://www.semanticscholar.org/faq>
- OpenCitations Index API v2: <https://api.opencitations.net/index/v2>
- OpenCitations downloads: <https://download.opencitations.net/>
- Zenodo statistics: <https://zenodo.org/help/statistics>
- Zenodo records and versions: <https://help.zenodo.org/docs/deposit/about-records/>
- Zenodo blog on the Asclepias broker (historical, search result only): <https://blog.zenodo.org/2019/01/10/2019-01-10-asclepias>
- Figshare API docs, Stats section: <https://docs.figshare.com/>
- ORCID Public API terms: <https://info.orcid.org/public-client-terms-of-service/>
- ORCID integration guide: <https://info.orcid.org/documentation/integration-guide/getting-started-with-your-orcid-integration/>

**Live API calls (2026-12-15)**
- `api.openalex.org`, `api.datacite.org`, `api.opencitations.net`, `api.crossref.org`, `api.semanticscholar.org`,
  `www.ebi.ac.uk/europepmc/webservices/rest`, `zenodo.org/api`, `api.figshare.com`, `stats.figshare.com`,
  `pub.orcid.org`, `archive.org/wayback/available`. Exact requests are in Findings 2.1 and 1.4.

**SerpApi and litigation**
- SerpApi Google Scholar Author API: <https://serpapi.com/google-scholar-author-api>
- Search Engine Journal, July 21, 2026: <https://searchenginejournal.com/court-dismisses-googles-dmca-claims-against-serpapi/583033>
- Search Engine Roundtable, Nov 10, 2026: <https://seroundtable.com/google-loses-again-against-serpapi-42508.html>
- PPC Land, Dec 12, 2026: <https://ppc.land/google-names-getty-and-musixmatch-in-its-third-swing-at-serpapi/>

**USCIS**
- USCIS Policy Manual Vol. 6 Part F Ch. 5, current as of Dec 9, 2026 (raw): <https://www.uscis.gov/policy-manual/volume-6-part-f-chapter-5>
- USCIS Policy Manual Vol. 6 Part F Ch. 2, current as of Dec 9, 2026 (raw): <https://www.uscis.gov/policy-manual/volume-6-part-f-chapter-2>

**Not read, no claim**
- Europe PMC REST docs (HTTP 403): <https://europepmc.org/RestfulWebService>
- Search Engine Land ruling article (HTTP 403): <https://searchengineland.com/google-loses-key-dmca-claims-against-serpapi-in-scraping-lawsuit-483185>
- Internet Archive terms; the Python `scholarly` package; the court docket itself.
