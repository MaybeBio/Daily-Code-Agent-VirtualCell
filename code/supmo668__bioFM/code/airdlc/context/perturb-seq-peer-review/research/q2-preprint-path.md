# Q2: The one preprint path, and whether it fits later peer review

**Question.** As of 2026-12-15, which single preprint server can a single author with no arXiv endorser use for an
ML / computational-biology paper? Is posting there, alongside the existing Zenodo (`10.5281/zenodo.24519260`) and
Figshare (`10.6084/m9.figshare.32086920`) copies, compatible with later submission to peer-reviewed journals and ML
conferences?

**Builds on, does not redo:** `projects/perturb-seq-eval/paper/SUBMISSION.md` Part 1 and Part 7 (arXiv 2026-01-21
endorsement rule; venue table measured 2026-11-21) and `research/PUBLISHING_VENUES.md`. Everything below was read on
**2026-12-15** unless marked otherwise. Most pages were read with `curl` and converted to text, so the quotes are
verbatim. Pages marked "(fetch tool)" were read through a summarising fetch tool and may be paraphrased. Check those
at source before relying on them. Anything unreadable is marked **not read, no claim**.

---

## Findings

### 0. Answer in brief

- **arXiv still needs a personal endorser for this author.** No arXiv page read today offers a route around that.
  The one other route found (HAL's transfer to arXiv) needs a French research affiliation.
- **Open today, with no endorser and CC BY 4.0 available:** Research Square, Preprints.org, bioRxiv and SSRN. Qeios
  is also open with CC BY 4.0, but it is a peer-review publishing platform rather than a plain preprint server.
- **Closed or unfit:** TechRxiv (no evidence of reopening; its site still returns 403), the OSF Preprints generalist
  server (suspended), BioHackrXiv (hackathon reports only, Markdown only) and OpenReview (venue-bound, not a preprint
  server).
- **Research Square** is the only open server whose own pages now confirm all of these: CC BY 4.0, computational
  research in scope, free, Google Scholar indexing, and a rule that does not bar papers that already exist elsewhere.
  This settles the two gaps Part 7 left open (licence and CS scope).
- **Every peer-reviewed target that could be read accepts a prior public preprint.** For the double-blind venues
  (TMLR, NeurIPS, ICML, ICLR), the conflict is not the preprint. It is that the submitted PDF must not identify or
  link to the named versions. That includes the Zenodo and Figshare DOIs, the GitHub repo and the pre-registration.
- **New fact that cuts against the project's framing:** both archive records describe themselves as **preprints** in
  their own metadata. Zenodo's resource type is `publication / preprint`. Figshare's `defined_type` is `preprint`.
  See section 3.

### 1. arXiv: the endorsement rule for a first `cs.LG` submission

From arXiv's own pages:

- Blog, 2026-01-21 (still current): *"As of January 21, 2026, arXiv will no longer accept institutional email
  addresses … as the sole qualifier of endorsement for new authors."* There are two paths. Path 1 needs *"both 1) an
  institutional email address from an academic/research institution and 2) previous authorship on an existing paper
  which has been accepted to the arXiv 'endorsement domain'"*. Path 2 is *"seeking personal endorsement directly from
  an established arXiv author in the same endorsement domain."* Also: *"arXiv staff cannot waive endorsement
  requirements or provide a personal endorsement for authors."*
- Endorsement help page: *"Your account may receive endorsement if: you have claimed ownership of a paper submitted
  by a co-author and your email address meets the institutional email criteria. Please note: some accounts with
  institutional email and claimed papers will still require personal endorsement."* And: *"If you are the submitting
  author or have claimed papers but do not have an institutional email: you will need to update your email address to
  an institutional email. Alternatively you can seek personal endorsement from an established arXiv author."*
- **Endorsement domain.** *"most high-level subject areas (e.g., hep-th, cond-mat, q-bio) are currently endorsement
  domains, with the notable exception of physics"*. So a `cs.LG` endorser can be any eligible author in the `cs`
  domain (`cs.MA`, `cs.AI` and so on), not only `cs.LG`. This is an inference from that sentence. arXiv does not
  name `cs` explicitly in the sentence. A `q-bio.QM` primary would need a `q-bio` endorser instead.
- **Endorser eligibility:** only papers *"submitted between three months and five years ago"* count, and the endorser
  *"must also have an active positive endorsement to that area"*. *"At least one positive endorsement is required per
  endorsement category."*
- **No route without an endorser was found for this author.** The address of record is an alumni address
  (SUBMISSION.md 7.1) and there is no prior arXiv paper. Path 1 fails on both conditions.
- **HAL to arXiv transfer is not a bypass for this author.** HAL's page: *"Public concerné: Déposant-auteur avec
  affiliation à l'ESR Français"* and *"arXiv n'accepte que les dépôts dont au moins un des auteurs est affilié à une
  institution française."* The same page adds that the transfer still points to arXiv's endorsement ("Parrainage
  arXiv"). It would also leave the paper on two servers (HAL and arXiv).
- **Licence and removal on arXiv** (relevant if an endorser does appear): *"CC BY 4.0"* is offered, and *"The license
  chosen is irrevocable and cannot be changed."* *"Articles that have been announced and made public cannot be
  completely removed. A withdrawal creates a new version … Previous versions will still be accessible, including the
  full text."*
- **Rate limit:** *"Each author may submit up to two new submissions per calendar month."*
- **Not re-read today:** arXiv's fee (no fee page was read) and arXiv's Google Scholar indexing (no arXiv statement
  was read).

### 2. Server status, scope, licence, removal, indexing, cost

| Server | Open? | Scope fit (own words) | CC BY 4.0? | Removal | Google Scholar (own words) | Cost | Endorser / affiliation gate |
|---|---|---|---|---|---|---|---|
| **Research Square** | **Yes** | *"multidisciplinary preprint server that posts research in all scientific areas"*; research articles: *"We specifically consider experimental, observational, or computational research articles"*; homepage "Featured Subjects" lists *"Computational Biology"* | **Yes, mandatory.** Policy: *"All preprints on the platform are published under a CC-BY 4.0 license."* ToS: *"provided to Us and Our users under the Creative Commons CC-BY License Agreement 4.0"* | *"Once preprints receive a DOI, we cannot remove them from the platform without cause."* Withdrawal posts a new version; *"Any previous versions of the preprint remain available."* | *"indexed through Crossref, Europe PMC, Google Scholar, Researcher, and Meta"* | *"Free to post"* | None found. Screen: *"Articles with strong conclusions, especially in the absence of fully accessible data, may also be screened out."* Formats: *".doc, .docx, .pdf"*. *"typically posted within 72 business hours"*. Screening rejections *"cannot be appealed"* |
| **Preprints.org** (MDPI); **readable today** (it was 403 on 2026-11-21) | **Yes** | *"welcomes research across all fields, including … Computer Science and Mathematics"* | **Yes, mandatory.** *"All preprints are posted using an open access Creative Commons CC BY 4.0 license"* | *"preprints cannot be completely removed once posted."* Withdrawal is at editors' discretion for misconduct, serious error and similar reasons | **No text statement found.** The "Visibility" section lists venues as logos only. Crossref DOI is confirmed: *"registered with a unique digital object identifier issued by Crossref"* | *"posted online free of charge"* | None. It asks for institutional email *"where possible"*. Screen includes *"The content has not been previously published"* and *"Manuscripts drawing strong conclusions without fully accessible supporting data may also be rejected."* Takes Word or LaTeX (*"including the .bib file"*). *"New versions of preprints receive a different DOI."* |
| **bioRxiv** | **Yes** | *"bioRxiv welcomes computational papers"*, but *"Simple automated/computational analyses of public data … are generally not sufficient"* (scope risk already noted in Part 7) | **Yes, optional.** Choices: *"CC BY, CC BY-NC, CC BY-ND, CC BY-NC-ND, CC0, or no reuse"* | *"bioRxiv's policy is that papers cannot be removed."* Withdrawal posts a statement; *"the original manuscript is still accessible"* | *"indexed by Google, all other search engines, Google Scholar, Crossref, Semantic Scholar, Europe PubMed Central, and Preprint Citation Index"* | *"There is no fee to submit articles to bioRxiv."* | Must *"supply an affiliation so there is an entity providing oversight"*. LaTeX must be converted to PDF |
| **SSRN** (Elsevier); **support pages readable today**, `ssrn.com` itself still 403 | **Yes** (submission FAQ updated 2026-11-12) | *"disciplines across the full research spectrum, including the applied sciences, health sciences, humanities, life sciences, physical sciences, and social sciences"*. Out of scope: *"Conference proceedings"*, *"Frameworks"*, *"Class assignments"* and others. No CS-specific sentence was read | **Yes, optional** (page updated 2026-07-21): *"Applying a CC license is entirely optional"*; options include *"CC BY"*. A licence *"is permanent"*. Revisions may only move to less restrictive licences | **Author-removable.** *"You retain the right to remove your paper from SSRN at any time."* Removal makes the paper *"not available to the SSRN or external search engines"* | **Not read, no claim** | *"free of charge"* | Needs *"current affiliations, and valid email addresses of all authors"* and an *"AI disclosure statement (if using AI)"*. *"Rejection decisions are final."* |
| **Qeios** | **Yes** | Policy names Physical, Health, Social and Life Sciences *"and their dependent fields"* per Scopus ASJC. Part 7 recorded "Computer Science" from 2026-11-21 | **Yes, mandatory.** *"All research content on Qeios … is made available under the terms of the Creative Commons Attribution 4.0 (CC BY 4.0) license"* | Retraction: *"withdrawn from the Qeios website, and a note is published in its place"* | Reviews are *"indexed in Google Scholar"*. No sentence on articles was read | Free if it *"attract[s] spontaneous reviewers"*. Pilot: *"US$999 per article"*. Pro subscription also available | **Caveat:** a Qeios preprint *"can be published as a regular journal article—known as the Version of Record"*. It is a peer-review platform, so a later journal could treat that step as prior publication |
| **HAL** (CCSD) | Open to eligible depositors | *"au service des chercheurs affiliés à des institutions académiques … également accessible aux chercheurs affiliés à des institutions académiques étrangères"* | Licence options at deposit: **not read, no claim** | *"deposits that, once accepted, deposits cannot be withdrawn"* | Not read, no claim | Not read, no claim | Academic affiliation is required. Whether an alumni affiliation qualifies: **not stated** |
| **TechRxiv** (IEEE) | **No evidence it has reopened** | — | COAR lists CC BY 4.0, but that entry was last updated *"5/31/21"*, so it is stale | — | — | — | `techrxiv.org`, `/faqs` and `/preprints` returned **HTTP 403** today. Search turned up no IEEE announcement of a new platform. Last first-hand status is still the principal's 2026-11-21 quote ("Submissions are temporarily closed") |
| **OSF Preprints** (generalist) | **No** | — | — | — | — | — | *"Effective 8/25/2025, submissions have been suspended to the generalist server"* (page updated 2026-10-29). Community servers on OSF are unaffected |
| **BioHackrXiv** (OSF community) | Open, but unfit | *"articles … derived from projects proposed and developed as part of a BioHackathon, CodeFest, VoCamps, Sprint or similar"*; *"We require the first, last or corresponding author to have participated in the event"* | Recommends CC-BY or CC0 | — | — | — | *"Format of the manuscript: by now only Markdown coverted to PDF"*. Suggests *"up to 10 pages"* |
| **OpenReview** | Not a preprint server | Venue-bound. Its docs route publications missing from DBLP to *"the OpenReview.net Archive page"*, which exists for profile expertise. No standalone posting service is documented | *"OpenReview requires every publication to have a license"*. The options list was not read | — | No DOI statement found | — | Independent researchers can register, but *"All personal emails will be moderated"* |
| engrXiv | No (Part 7, 2026-11-21; not re-read) | — | — | — | — | — | — |
| Authorea | **Not read** (HTTP 403). No claim | — | — | — | — | — | — |

**One-server language from the servers themselves** (this matches the project's standing constraint):
- bioRxiv: *"We strongly recommend that a preprint be posted on only one server … Manuscripts already present on
  other preprint servers will not be posted."*
- Preprints.org: *"We recommend against posting the same paper to multiple preprint servers."*
- Research Square: *"Our policies currently do not preclude posting submissions whose titles match those of
  preprints posted to other servers."* Its linked post "on preprint duplication" redirected to the homepage: **not
  read**.

### 3. Do the Zenodo and Figshare copies count as "prior publication" or "already on a preprint server"?

**Measured today (public APIs):**
- Zenodo `24519260`: `resource_type = {'title': 'Preprint', 'type': 'publication', 'subtype': 'preprint'}`, licence
  `cc-by-4.0`, published 2026-11-25.
- Figshare `32086920` v9: `defined_type_name = 'preprint'`.

The project calls Zenodo and Figshare "archives, not preprint servers" (SUBMISSION.md Part 1). That is the project's
own reading. The records themselves say "Preprint". No server page read today defines whether a general repository
holding a record typed "Preprint" counts as a "preprint server".

| Server | Its rule (verbatim) | Effect on the Zenodo/Figshare copies |
|---|---|---|
| arXiv | No prior-existence bar was found. Duplicate rule covers arXiv-internal duplicates: *"If we notice that an author has made multiple similar submissions … we may request that the submissions be consolidated or versioned."* Rights: submitter *"must have the legal authority to grant the selected license"* | No conflict was found in arXiv's text. CC BY on Zenodo does not restrict the author from granting CC BY again |
| Research Square | *"A submission that has already been published at a journal will not be posted as a preprint."* Matching titles on other servers are not precluded | Zenodo and Figshare are not journals, so on its text the copies are no bar |
| Preprints.org | Screen: *"The content has not been previously published."* | "Published" is not defined. Whether a DOI'd Zenodo/Figshare "Preprint" counts: **unknown. The screener decides** |
| bioRxiv | *"the content is unpublished at the time of submission"* and *"Manuscripts already present on other preprint servers will not be posted."* | **Most exposed.** A screener could read a DOI'd record labelled "Preprint" as either. Unresolved by its pages |
| SSRN | Accepts *"Citation, if published"*; out of scope *"Published papers in certain disciplines"* | No bar found for this case. Its "certain disciplines" list was not read |
| Qeios | *"encourages the posting of preprints in venues of the authors' choice"* | No bar found |
| HAL | Typing note: *"The publication type 'Preprint / working document' is used for unpublished document."* | No bar on prior repository copies was read |

**Separate observation, outside the question but relevant to "the records do not disagree on reuse terms":** the
Figshare public API returns `license: {value: None, name: None, url: None}` for versions 6 to 9. This may be an API
artifact. The Figshare landing page was not checked.

### 4. Preprint policies of the likely peer-reviewed targets

| Target | Prior public preprint allowed? (verbatim) | Prior-publication rule | Review model; what it means for a public, named preprint plus archives |
|---|---|---|---|
| **TMLR** | Author guide: *"Authors are also allowed to upload their submissions to arXiv or other preprint servers at any time, either anonymously or including their identity, though double blind of the TMLR submission itself must be maintained by not linking to another version that includes the authors' names."* | *"There should not be any reuse … between the submitted paper and any paper which has been published, accepted for publication, or submitted in parallel at another archival, peer-reviewed venue. It is acceptable … on preprint servers such as arXiv and bioRxiv."* | *"open-reviewing, double-blind"*. *"Reviewers are expected not to … search[] for related presentations or arXiv preprints."* Submissions *"are licensed under CC BY 4.0"*. **Conflict:** the submitted PDF must not link to the Zenodo/Figshare DOIs or the GitHub repo. Quota: *"Generalized Harmonic Quota Rule"* |
| **JMLR** | *"Authors may submit work to JMLR that is already available as a preprint, for example on arXiV or personal websites."* | *"cannot have been published previously in any other journal"*; *"JMLR does not allow simultaneous submission to conferences or other journals."* | No anonymity requirement was found on the author-info page. *"There are no publication fees."* No conflict found |
| **PLOS ONE** | *"We will consider manuscripts that have been deposited in preprint servers such as bioRxiv or arXiv"*; *"posting on preprint servers will not preclude consideration"* | *"does not accept … studies that have already been published, in whole or in part, elsewhere in the peer-reviewed literature"*. Authors *"must indicate whether there are any related manuscripts under consideration or published elsewhere"* | Review model not read. No conflict found. Disclose the preprint and archives at submission |
| **PeerJ Computer Science** | **Not read, no claim.** `peerj.com` returned 403 or JS-only pages (`/about/policies-and-procedures/cs`, `/about/author-instructions/cs`). A secondary search summary cited a SHERPA entry listing arXiv as permitted; SHERPA itself returned 403 | — | — |
| **Bioinformatics** (OUP) | (fetch tool) *"As an author, you retain the right to make an Author's Original Version (preprint) available through various channels"*; *"If accepted, you are required to update the status of any preprint, including adding your published paper's DOI."* | (fetch tool) *"It has not been published in any other publication."*; *"The submitting author must disclose in their cover letter and provide copies of all related or similar preprints"* | (fetch tool) *"single-anonymized peer review"*, so a named preprint is not an anonymity conflict. Licence CC BY; the APC figure was not captured. curl got 403. Read via the fetch tool from `/author-guidelines` |
| **Bioinformatics Advances** | **Not read, no claim** (403 via curl; the fetch tool got 404 on `/general-instructions`) | — | — |
| **Patterns** (Cell Press) | **Not read, no claim.** `cell.com` returned 403 to curl and the fetch tool. A secondary search summary says Cell Press accepts submissions *previously posted* on arXiv, bioRxiv or SSRN, and does not support posting *revisions that respond to peer review*. Unverified | — | — |
| **Scientific Reports** | *"allows and encourages prior publication on recognized community preprint servers … The details of the preprint server concerned and any accession numbers should be included in the cover letter"*; *"Neither conference presentations nor posting on recognised preprint servers constitute prior publication."* | *"This policy does not extend to preprints available to the media or that are otherwise publicized outside the scientific community"* during consideration | Review model not read on this page. Licence: *"CC BY-NC-ND … or CC BY"*. Whether Zenodo/Figshare are "recognised" servers: **not stated** |
| **NeurIPS** (2026 Main Track Handbook; the 2027 handbook is not published, 404) | *"The existence of non-anonymous preprints (on arXiv or other online repositories, personal websites, social media) will not result in rejection."*; *"Authors may submit anonymized work to NeurIPS that is already available as a preprint (e.g., on arXiv) without citing it."* The preprint must use the style file's *"preprint"* option, not *"final"*, and must not say *"Under review at NeurIPS"* | *"any other archival submission by an overlapping set of authors"* is treated as prior work. *"submitting work to NeurIPS and then later submitting the same work to another archival venue while it is still under review"* is prohibited | Double-blind. *"This policy applies to any supplementary or linked material as well, including code. If you are including links to any external material, it is your responsibility to guarantee anonymous browsing."* *"aggressive advertising of papers under submission may be deemed a violation."* **Conflict:** Zenodo, Figshare, GitHub and pre-registration links in the PDF |
| **ICML 2027** (CFP live; deadlines: abstract 2027-01-14, paper 2027-01-22 AoE) | *"Authors are allowed to post versions of their work on preprint servers such as arXiv."* | *"may not submit papers that are identical, or substantially similar, to versions that have been previously published, accepted for publication, or submitted in parallel to other conferences or journals"* | Double-blind. *"If the authors have posted or plan to post a non-anonymized version of the paper online before the ICML decisions are made, the submitted version must not refer to the non-anonymized version."* *"Authors should not include links to non-anonymized repositories."* The CFP also says *"ICML is planning to make some updates to the submission process … We will announce them by December 15"*. Not seen in today's read |
| **ICLR 2027** (deadline passed: paper 2026-09-25; the 2028 call is not published) | *"papers that have appeared on non-peer reviewed websites (like arXiv) … do not violate the policy"*; *"Submission of the paper to archival repositories such as arXiv is allowed during the review period."* | Same identical or substantially-similar rule as ICML | *"Any paper where author identity is revealed in either the main text or the supplementary material will be desk rejected."* *"related arxiv papers by the same authors do not break anonymity"*. Every submission, even a rejected one, becomes public with names after decisions |

**Single first-time author notes (ICML 2027 and ICLR 2027):** both say *"Each author may appear on at most one
submission in which no author is an eligible reciprocal reviewer."* Eligibility needs a prior accepted paper at a
listed venue. ICLR 2027 states both that unqualified authors *"are exempt from this requirement"* and that *"If none
of the authors are registered as a reviewer, it will result in desk rejection."* How these two sentences combine for
a sole unqualified author is not settled by the text.

**What the venue texts mean for "archival" (an inference from the wording, not a ruling by any venue):** TMLR, ICML,
ICLR and NeurIPS draw the prior-work line at *archival, peer-reviewed* venues or published proceedings. Zenodo and
Figshare do no peer review, so on that wording the copies sit with arXiv-style postings, not with prior
publications. No venue names Zenodo or Figshare.

---

## Open questions

1. **Whether bioRxiv and Preprints.org screeners will treat the Zenodo/Figshare records typed "Preprint" as prior
   posting or prior publication.** Their pages do not say. Only the server can answer, by asking or by submitting.
   This matters most for bioRxiv's *"already present on other preprint servers"* rule.
2. **Whether the project's "archives, not preprint servers" framing still holds now that both records self-describe
   as preprints.** Changing a record's resource type is possible on Zenodo (Part 7.0 notes it), but whether to do it
   is a decision for `/define`.
3. **TechRxiv's reopening date.** Its site returns 403 and no IEEE announcement was found. Status is still unknown
   beyond the principal's 2026-11-21 quote.
4. **Google Scholar indexing for Preprints.org, SSRN, HAL and Qeios articles.** No first-hand statement was read.
   Research Square and bioRxiv are confirmed.
5. **SSRN computer-science scope** (no CS-specific sentence was read) and its "published papers in certain
   disciplines" list.
6. **HAL eligibility for an alumni affiliation**, and HAL's licence options. Neither was read.
7. **PeerJ Computer Science, Bioinformatics Advances and Patterns preprint policies.** Not read first-hand (403/404).
   The Bioinformatics policy was read only through a summarising tool.
8. **Scientific Reports' "recognised community preprint servers".** Whether Research Square, Preprints.org or SSRN
   (or Zenodo/Figshare) qualify is not defined on the page read. Research Square is a Springer Nature company; that
   page does not mention it.
9. **ICML 2027's announced 2026-12-15 process update** was not seen in today's read. The NeurIPS 2027 handbook is not
   published yet (404), so the 2026 handbook is the latest text.
10. **Anonymisation scope for double-blind venues.** The paper's integrity and provenance claims cite archive DOIs,
    git tags, a repository URL and a pre-registration. How to present these anonymously is a `/define` or `/design`
    matter. The venue texts above only say what must not be linked.
11. **The Figshare licence reads as null in the public API** (v6 to v9). This was not checked on the landing page.
12. **ICLR 2027 reciprocal-reviewer wording for a sole, unqualified author** reads as internally inconsistent (see
    section 4).

---

## Sources

All read 2026-12-15 unless noted. "curl" means verbatim text extraction. "fetch tool" means a summarising fetch that
may paraphrase.

**arXiv**
- arXiv blog, *Attention Authors: updated endorsement policy* (2026-01-21): https://blog.arxiv.org/2026/01/21/attention-authors-updated-endorsement-policy/ (curl)
- arXiv endorsement help: https://info.arxiv.org/help/endorsement.html (curl)
- arXiv licences: https://info.arxiv.org/help/license/index.html (curl)
- arXiv withdraw/retract: https://info.arxiv.org/help/withdraw.html (curl)
- arXiv content moderation: https://info.arxiv.org/help/moderation/index.html (curl)

**Servers**
- Research Square editorial policies: https://www.researchsquare.com/legal/editorial (curl)
- Research Square terms of service: https://www.researchsquare.com/legal/terms-of-service (curl)
- Research Square preprints page: https://www.researchsquare.com/researchers/preprints (curl)
- Research Square home: https://www.researchsquare.com/ (curl)
- Research Square, *On preprint duplication*: https://www.researchsquare.com/blog/on-preprint-duplication (redirected to the homepage; **not read**)
- Preprints.org instructions for authors: https://www.preprints.org/instructions-for-authors (curl)
- Preprints.org about: https://www.preprints.org/about (curl)
- bioRxiv FAQ: https://www.biorxiv.org/about/FAQ (curl)
- bioRxiv submission guide: https://www.biorxiv.org/submit-a-manuscript (curl)
- SSRN, Creative Commons licensing (updated 2026-07-21): https://www.elsevier.support/ssrn/answer/cc-licensing (curl)
- SSRN copyright policy (updated 2026-08-03): https://www.elsevier.support/ssrn/answer/copyright-policy (curl)
- SSRN remove my paper: https://www.elsevier.support/ssrn/answer/remove-my-paper (curl)
- SSRN retraction and removal (updated 2024-11-14): https://www.elsevier.support/ssrn/answer/ssrn-retraction-and-removal-policy (curl)
- SSRN get started / eligibility (updated 2026-11-12): https://www.elsevier.support/ssrn/answer/get-started (curl)
- SSRN what is SSRN: https://www.elsevier.support/ssrn/answer/what-is-ssrn (curl)
- SSRN how papers get on SSRN: https://www.elsevier.support/ssrn/answer/how-do-papers-get-on-ssrn (curl)
- ssrn.com home and FAQ: https://www.ssrn.com/index.cfm/en/ and https://www.ssrn.com/index.cfm/en/ssrn-faq/ (HTTP 403; **not read**)
- Qeios publishing policy (updated 2026-11-17): https://www.qeios.com/publishing-policy (curl)
- Qeios plans: https://www.qeios.com/plans (curl)
- HAL documentation home: https://doc.hal.science/en/ (curl; fetch tool also used)
- HAL legal aspects: https://doc.hal.science/en/legal-aspects/ (curl)
- HAL to arXiv transfer: https://doc.hal.science/deposer/transfert-hal-arxiv/ (curl)
- HAL FAQ: https://doc.hal.science/en/faq/ (curl)
- TechRxiv: https://www.techrxiv.org/ , https://www.techrxiv.org/faqs , https://www.techrxiv.org/preprints (HTTP 403; **not read**)
- COAR directory, TechRxiv entry (last updated 2021-05-31; stale, secondary): https://doapr.coar-repositories.org/repositories/techrxiv/ (curl)
- Web searches for a TechRxiv reopening found no announcement. Results included https://www.techrxiv.org/preprints and https://innovate.ieee.org/techrxiv_launch/
- OSF Preprints generalist suspension (updated 2026-10-29): https://help.osf.io/article/687-osf-preprints-suspension (curl)
- BioHackrXiv about: https://guide.biohackrxiv.org/about.html (curl)
- BioHackrXiv submission guidelines: https://guide.biohackrxiv.org/submission_guidelines.html (curl)
- OpenReview FAQ, independent researcher sign-up: https://docs.openreview.net/getting-started/frequently-asked-questions/i-am-an-independent-researcher-how-do-i-sign-up.md (curl)
- OpenReview FAQ, licence not listed: https://docs.openreview.net/getting-started/frequently-asked-questions/how-do-i-upload-a-publication-with-a-license-that-is-not-listed.md (curl)
- OpenReview, manually adding a publication: https://docs.openreview.net/v1/getting-started/creating-an-openreview-profile/manually-adding-a-publication-to-your-profile.md (curl)
- OpenReview about: https://openreview.net/about (curl)
- Authorea: https://www.authorea.com/ (HTTP 403; **not read**)

**Archive records (public APIs)**
- Zenodo record 24519260: https://zenodo.org/api/records/24519260
- Figshare article 32086920 v6–v9: https://api.figshare.com/v2/articles/32086920/versions/9 (and v6–v8)

**Peer-reviewed targets**
- TMLR editorial policies: https://jmlr.org/tmlr/editorial-policies.html (curl)
- TMLR author guide: https://jmlr.org/tmlr/author-guide.html (curl)
- JMLR information for authors: https://www.jmlr.org/author-info.html (curl)
- PLOS ONE criteria for publication: https://journals.plos.org/plosone/s/criteria-for-publication (curl)
- PLOS ONE ethical publishing practice: https://journals.plos.org/plosone/s/ethical-publishing-practice (curl)
- PLOS ONE preprints: https://journals.plos.org/plosone/s/preprints (curl)
- Scientific Reports editorial policies: https://www.nature.com/srep/journal-policies/editorial-policies (curl)
- Bioinformatics author guidelines: https://academic.oup.com/bioinformatics/pages/author-guidelines (fetch tool; curl 403)
- Bioinformatics instructions for authors: https://academic.oup.com/bioinformatics/pages/instructions_for_authors (fetch tool; link page only)
- Bioinformatics Advances: https://academic.oup.com/bioinformaticsadvances/pages/general-instructions (403/404; **not read**)
- PeerJ CS: https://peerj.com/about/policies-and-procedures/cs , https://peerj.com/about/author-instructions/cs , https://peerj.com/about/policies-and-procedures/ (403 or JS-only; **not read**)
- Patterns / Cell Press: https://www.cell.com/patterns/authors , https://www.cell.com/patterns/information-for-authors , https://www.cell.com/cell-press-preprint-policy (403; **not read**)
- SHERPA entries (secondary, 403 to curl; seen only via search summaries): https://v2.sherpa.ac.uk/id/publication/39246 (Patterns), https://v2.sherpa.ac.uk/id/publication/32191 (PeerJ CS)
- NeurIPS 2026 call for papers: https://neurips.cc/Conferences/2026/CallForPapers (curl)
- NeurIPS 2026 main track handbook: https://neurips.cc/Conferences/2026/MainTrackHandbook (curl)
- NeurIPS 2027 call for papers: https://neurips.cc/Conferences/2027/CallForPapers (404; not yet published)
- ICML 2027 call for papers: https://icml.cc/Conferences/2027/CallForPapers (curl)
- ICML 2027 author instructions: https://icml.cc/Conferences/2027/AuthorInstructions (curl)
- ICLR 2027 call for papers: https://iclr.cc/Conferences/2027/CallForPapers (curl)
- ICLR 2027 author guidelines: https://iclr.cc/Conferences/2027/AuthorGuidelines (curl)

**Prior repository docs (read, not redone)**
- `projects/perturb-seq-eval/paper/SUBMISSION.md` (Part 1, Part 7)
- `research/PUBLISHING_VENUES.md`
- `workstreams/perturb-seq-peer-review/define/readback.md`
