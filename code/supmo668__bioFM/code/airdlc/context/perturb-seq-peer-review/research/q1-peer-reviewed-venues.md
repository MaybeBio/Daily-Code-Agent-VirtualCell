# Q1 — Peer-reviewed venues for the Perturb-seq multi-agent-confidence paper

Research question (one only): which legitimate peer-reviewed journals or peer-reviewed
conference/workshop proceedings are realistic targets, as of 2026-12-15, for
"Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It? A Pre-registered Test on
Perturb-seq" (single author, alumni affiliation, no grant; already archived on Zenodo
10.5281/zenodo.24519260 and Figshare, CC BY 4.0), and what verifiable evidence exists for each
venue's peer review and editorial board.

Scope read from the manuscript (abstract, introduction, conclusion only): a pre-registered empirical
ML study of whether confidence signals across role-specialised LLM agents predict task difficulty for
adaptive test-time compute. Testbed: Perturb-seq response prediction on two K562 screens. Five
pre-registered hypotheses. The headline confidence signal passes only after error feedback, so the
result is negative or mixed with respect to the question asked. The cross-screen transfer criterion
fails. A corrections appendix supersedes v0.5.0. The contribution is primarily ML (test-time compute,
multi-agent LLM systems), and the biology is the testbed.

Knowledge only. This doc does not review the science and does not prescribe what to do.

---

## Findings

### F0. How the evidence was gathered, and how far to trust each kind

All pages were read on **2026-12-15**. Four kinds of evidence appear below, and each claim is tagged
with one of them:

- **[raw]**: the venue's own HTML, fetched with curl and reduced to text. Quotes tagged [raw] are
  verbatim from that text.
- **[fetch]**: read through a summarising fetch tool. Wording may be paraphrased, so check it at the
  source before quoting it onward.
- **[DOAJ]**: the journal's record from the DOAJ public API (`doaj.org/api/search/journals/issn:…`).
  These are journal-declared fields that DOAJ has vetted. All records were last updated 2026-09-17.
  DOAJ listing is itself a positive whitelist signal.
- **[search]**: web-search snippet only, not the venue's page. This is **secondary and makes no
  claim**. It is recorded only to say what still needs a first-hand read.

The following returned HTTP 403, 404, or a bot wall and were **not read, no claim**: plos.org/publish/fees,
peerj.com (every page), academic.oup.com editorial-board and about pages (except two reached via
[fetch]), royalsocietypublishing.org (every page), cell.com and sciencedirect.com (Patterns), and
dblp.org (Anubis bot wall, so **no DBLP indexing claim is made for any venue**).

### F1. Cross-cutting facts that decide most venues

1. **Prior Zenodo and Figshare posting.** No venue read names Zenodo or Figshare. Each one names
   "preprint servers" and gives arXiv or bioRxiv as examples. Some also allow personal websites
   (JMLR, ISMB). Whether a DataCite-registered **repository** deposit counts as a "preprint server"
   posting is not stated by any venue. See Open questions.
2. **CC BY 4.0 prior version.** TMLR licenses every submission CC BY 4.0 from submission onward
   [raw], so there is no conflict. PLOS ONE, ISMB/Bioinformatics, Bioinformatics Advances,
   Scientific Reports and PeerJ CS publish CC BY [DOAJ]/[raw]. No venue read addresses an
   already-CC-BY earlier version explicitly.
3. **Double-blind venues** (TMLR, ICML) still allow public preprints. TMLR additionally requires that
   the submission not link to a named version. The manuscript currently prints the author's name and
   ORCID and links the named GitHub repository and Zenodo record.
4. **Single author.** No venue read restricts single-author papers. The barriers that do bite are
   reviewing-service rules: ACL ARR (F3, excluded) and ICML's reciprocal-review eligibility (F2.2).
5. **Registered Reports are not available for this paper as such.** RR formats peer-review a Stage-1
   protocol before results exist, and this study's results already exist. That is general knowledge
   of the format, not a venue quote. The paper's pre-registration is an in-repo document, so it
   would be presented as an ordinary research article that reports a pre-registered analysis.
6. **Alumni email.** ICML states [raw]: "If you sign up for OpenReview with an institutional email,
   your account will be activated immediately; otherwise it can take up to two weeks for your account
   to be activated." TMLR states [raw]: "All authors must have complete and active OpenReview
   profiles". Whether an alumni.cmu.edu address counts as institutional for OpenReview was not read
   (no claim).

### F2. Candidate venues (12 assessed)

#### F2.1 Transactions on Machine Learning Research (TMLR). Journal. JMLR Inc. (OpenReview)

- **Type:** journal with rolling submission, ISSN 2835-8856 [raw home].
- **Fit and negative results:** TMLR "emphasizes technical correctness over subjective significance"
  [fetch home]. Its acceptance criteria [raw] are "Are the claims made in the submission supported by
  accurate, convincing and clear evidence?" and "Would at least some individuals in TMLR's audience be
  interested in knowing the findings of this paper?" The criteria page [raw] also says significance
  should not "be used as a reason to reject work that isn't considered 'significant' or 'impactful'
  because it isn't achieving a new state-of-the-art on some benchmark. Nor should it form the basis
  for rejecting work on a method considered not 'novel enough'". There is no dedicated
  pre-registration track (none found).
- **Fee:** [raw] "TMLR imposes no fees or payments to authors, reviewers, action editors, or
  editors-in-chief." [DOAJ] has_apc false.
- **Prior posting:** [raw] "It is acceptable for a submission to overlap with the author's previous
  work if it was shared at venues or tracks that are publicly declared, in writing, to be
  non-archival, such as workshops, or on preprint servers such as arXiv and bioRxiv." The author
  guide [raw] says: "Authors are also allowed to upload their submissions to arXiv or other preprint
  servers at any time, either anonymously or including their identity, though double blind of the
  TMLR submission itself must be maintained by not linking to another version that includes the
  authors' names."
- **Licence:** [raw] "All TMLR submissions, from the time of submission to final publication, are
  licensed under CC BY 4.0. At all times, copyright is retained by the authors."
- **AI writing:** [raw] "LLMs may be used as general-purpose assistive tools. Whichever tools are used,
  authors are fully responsible for content…", "Low-quality contributions … that appear to be largely
  LLM-generated will be closely examined", and "LLMs are not eligible for authorship." The page states
  no explicit disclosure requirement.
- **Review process:** [raw] "TMLR uses an open-reviewing, double-blind process." [raw] "An action
  editor will be assigned to the submission within a week." Three reviews are mentioned, and final
  recommendations come "once at least two weeks have elapsed after all 3 reviews became public." No
  overall time-to-decision figure is published on the page. [DOAJ] publication_time_weeks is 16.
- **Board:** [raw] the editorial board page names the Editors-in-Chief (Laurent Charlin, HEC
  Montréal; Gautam Kamath, University of Waterloo; Yoshitomo Matsubara, Yahoo!; Naila Murray, Meta AI;
  Nihar B. Shah, CMU) and a managing editor, and lists the action editors with OpenReview and Scholar
  links.
- **Indexing:** [DOAJ] listed. Scopus, WoS and DBLP: not read, no claim.
- **Deciding fact:** no fee, plus an explicit "claims supported by evidence + interest, not
  novelty/significance" criterion, plus CC BY.
- **Proof URLs:** review: https://jmlr.org/tmlr/editorial-policies.html ;
  https://jmlr.org/tmlr/acceptance-criteria.html. Board: https://jmlr.org/tmlr/editorial-board.html

#### F2.2 ICML 2027 (44th ICML, Rio de Janeiro). Conference proceedings (PMLR)

- **Type:** archival proceedings. [raw] "the latest camera-ready version of the paper will be published
  in the ICML 2027 proceedings through PMLR."
- **Fit and negative results:** [raw] each submission must pick one Contribution Type, and the types
  include "Negative Results". The contribution-types page says advances "may take the form of …
  informative negative results". The CFP review criterion still reads [raw] "original and rigorous
  research of significant interest to the machine learning community".
- **Deadlines:** [raw CFP and Dates] "Submission site opens: January 8, 2027." "Suggested OpenReview
  account creation deadline: December 31, 2026 AOE." "Abstract submission deadline: January 14, 2027
  11:59 PM AOE." "Full paper submission deadline: January 22, 2027 11:59 PM AOE." First-stage
  rejection notification is Feb 23 '27. Format is 8 pages plus unlimited references and appendix.
- **Fee:** no APC. [raw] "For proceedings-only papers, at least one of the authors must obtain virtual
  registration." The registration price was **not read, no claim**. In-person attendance is optional
  [raw].
- **Prior posting:** [raw] "If the authors have posted or plan to post a non-anonymized version of the
  paper online before the ICML decisions are made, the submitted version must not refer to the
  non-anonymized version." The dual-submission rule [raw] bars versions "previously published,
  accepted for publication, or submitted in parallel to other conferences or journals". Workshops
  "without published proceedings do not violate the dual-submission policy." Zenodo and Figshare are
  not mentioned.
- **AI writing:** [raw] "ICML 2027 requires authors to disclose substantive use of generative AI tools
  in conducting the research or preparing the submission." It also says "When generative AI is part of
  the research methodology itself, its use must also be described in the paper".
- **Single author and reciprocal review:** [raw] "an author who does not meet them [reciprocal reviewer
  eligibility criteria] may appear on at most 2 submissions." This is not a bar for one paper.
- **Board / PC:** organizing committee and program committee pages are linked from the CFP (not
  enumerated here).
- **Indexing:** PMLR. Scopus and DBLP were not read, no claim.
- **Deciding fact:** the only realistic top-tier ML deadline after 2026-12-15 that has an explicit
  "Negative Results" type: abstract due 2027-01-14 and paper due 2027-01-22. OpenReview activation
  can take two weeks without an institutional email.
- **Proof URLs:** https://icml.cc/Conferences/2027/CallForPapers ;
  https://icml.cc/Conferences/2027/Dates ; https://icml.cc/Conferences/2027/ContributionTypes ;
  https://icml.cc/Conferences/2027/AuthorInstructions

#### F2.3 PLOS ONE. Journal. Public Library of Science

- **Fit and negative results:** [raw] "In keeping with our mission to publish all valid research, we
  consider negative and null results." [raw review page] "The editors make decisions on submissions
  based on scientific rigor, regardless of novelty." Scope [raw] is "the natural sciences, medical
  research, engineering, as well as the related social sciences and humanities".
- **Fee:** [DOAJ] max APC USD 2,477, with a waiver (https://www.plos.org/fee-assistance). The fees
  page itself returned 403, so the amount is DOAJ-declared and not read on plos.org. A Registered
  Report article fee appeared only in [search], no claim.
- **Prior posting:** [raw] "PLOS supports authors who wish to share their work early through
  deposition of manuscripts in preprint servers. This does not impact consideration of the manuscript
  at any PLOS journal. We will consider manuscripts that have been deposited in preprint servers such
  as bioRxiv or arXiv, published as a thesis, or presented at conferences." [raw] "PLOS One does not
  accept for publication studies that have already been published, in whole or in part, elsewhere in
  the peer-reviewed literature."
- **AI writing:** [raw] "AI tools may be used to support development or revision of a PLOS
  submission. However, articles should report the listed authors' own work and ideas, and AI tools
  cannot be listed as authors". [raw FAQ] "PLOS does not forbid AI use, we only require that it is used
  responsibly and disclosed transparently".
- **Time:** [raw] "Time to First Decision" median is 45 days for Jan–Jun 2023, the latest column
  shown. Time to Acceptance is 188 days. Acceptance rate is 30.74%. Desk rejection is 30.82%. [DOAJ]
  gives 29 weeks to publication.
- **Review model:** [DOAJ] single anonymous.
- **Indexing:** [raw] "Crossref, Dimensions, DOAJ, Google Scholar, PubMed, PubMed Central, Scopus, and
  Web of Science."
- **Board:** [raw] "The PLOS ONE Editorial Board is powered by thousands of academic experts … The list
  of Editorial Board members syncs daily with Editorial Manager." The list is searchable by name and
  section.
- **Deciding fact:** an explicit negative/null-results policy, plus "rigor regardless of novelty",
  plus the broadest indexing (incl. PubMed). Cost is an APC of about USD 2,477 with fee assistance
  available.
- **Proof URLs:** review: https://journals.plos.org/plosone/s/editorial-and-peer-review-process ;
  https://journals.plos.org/plosone/s/criteria-for-publication. Board:
  https://journals.plos.org/plosone/static/editorial-board

#### F2.4 ISMB/ECCB 2027 Proceedings (published in *Bioinformatics*, OUP). Conference proceedings

- **Type:** [raw] "Proceedings publications are part of an online-only special issue of Bioinformatics
  and are open access (CC-BY), fully citable, and indexed by Medline and ISI."
- **Fit:** [raw] the call invites "theoretical, computational, and statistical advances in computational
  biology", including "artificial intelligence/machine learning". It has a "Regulatory and Functional
  Genomics" area covering "single-cell RNA techniques". No negative-results statement was found.
  The paper's main claim concerns compute allocation in LLM agent systems, so the topical fit is
  through the testbed, not the claim.
- **Deadline:** [raw EasyChair] "Proceedings Submission Deadline January 14, 2027" and "Proceedings
  Notifications March 2, 2027". The conference is July 18–22, 2027, Copenhagen. The ISCB call page's
  Key Dates table did not render in the fetched HTML.
- **Fee:** [raw] "Authors of accepted Proceedings papers are responsible for the publication fee of
  $1052 USD." Waiver: [raw] "If your manuscript is accepted and you are unable to pay for the
  publication fees in part or in full, you may submit a fee waiver request". Registration: [raw]
  "Paper presenters must register and pay to attend and present at the conference." The registration
  price was not read.
- **Prior posting:** [raw] "conference presentations, posting on recognized preprint servers (such as
  arXiv, bioRxiv, and PeerJ preprints), or posting on a personal or employer's website do not
  constitute prior publication."
- **Format and review:** [raw] 9 pages inclusive, OUP template, structured abstract. "submissions are
  not double-blind". "three reviews will be sought". Code is mandatory: "Lack of code or
  reproducibility will be grounds for rejection."
- **AI writing:** [raw] it follows "the ISCB policy for acceptable use of large language models". The
  policy text itself was not read.
- **Board / PC:** the call names area chairs per area, for example Regulatory and Functional Genomics:
  Yuri Pritykin, Xiaowo Wang, Xiuwei Zhang. The call also mentions transfer to Bioinformatics
  Advances.
- **Deciding fact:** a deadline of 2027-01-14, the lowest fee among the APC venues (USD 1,052, with a
  waiver route), and Medline/ISI indexing. Fit is through the biology testbed, and paid in-person
  presentation is required.
- **Proof URLs:** https://www.iscb.org/ismbeccb2027/call-for-submissions/proceedings ;
  https://easychair.org/cfp/ismbeccb2027

#### F2.5 Scientific Reports. Journal. Nature Portfolio (Springer Nature)

- **Fit:** [raw] "Our editorial process focuses on the robustness and validity of your research …
  rather than making subjective decisions on your manuscripts." [raw] reviewers assess "technical
  soundness and scientific validity". Scope [raw]: "all areas of the natural sciences, psychology,
  medicine and engineering". No explicit negative-results sentence was found on the pages read.
- **Fee:** [raw] "Authors who publish in Scientific Reports are required to pay an article processing
  charge (APC)." The amount did not render in HTML. [DOAJ] gives USD 2,850, EUR 2,490 or GBP 2,290.
  The waiver URL [DOAJ] is Springer Nature's "APC waiver countries" list, which is country-based.
  Eligibility for a US-based author was not read, no claim.
- **Prior posting:** [raw] "(Neither conference presentations nor posting on recognized preprint
  servers constitute prior publication.)"
- **AI writing:** the Nature Portfolio AI policy [raw] lists as not permitted "Using an LLM to generate
  core research reasoning without disclosure" and "Assigning authorship or accountability to AI
  systems". The exact disclosure location was not extracted.
- **Time:** [raw] "We aim to make our first decisions on your manuscript within 45 days of submission."
- **Indexing:** [raw] "Web of Science, Scopus, Dimensions, Google Scholar, DOAJ and SAO/NASA ADS."
  PubMed is not listed on that page.
- **Review model:** [DOAJ] single anonymous. [raw] "reviewers are not identified to the authors".
- **Deciding fact:** a validity-not-impact policy, a 45-day first-decision target, WoS and Scopus
  indexing, and the highest APC among the general journals (USD 2,850) with only country-based
  waivers.
- **Proof URLs:** review: https://www.nature.com/srep/about/editorial-process. Board:
  https://www.nature.com/srep/about/editors (fetched, 11 MB list, HTTP 200).

#### F2.6 PeerJ Computer Science. Journal. PeerJ Inc.

- **All peerj.com pages returned 403 or a JS wall: not read, no claim on the venue's own wording.**
- [DOAJ]: APC max USD 1,395 (DOAJ notes the pricing URL https://peerj.com/pricing/). Waiver: yes.
  Review: "Unspecified peer review", with the review URL at the policies page's open-peer-review
  section. Board URL: http://peerj.com/academic-boards/editors/cs. Licence: CC BY. Publication time:
  10 weeks.
- [search] gave conflicting APCs (USD 1,395, 1,888 and 2,155) and only a third-party claim that it
  welcomes negative results. No claim.
- **Deciding fact:** the lowest DOAJ-declared APC among the CS journals and a CS scope, but none of
  its policies could be verified first-hand.
- **Proof URLs (unread):** https://peerj.com/about/policies-and-procedures/cs ;
  http://peerj.com/academic-boards/editors/cs

#### F2.7 Bioinformatics Advances. Journal. Oxford University Press / ISCB

- **Fit:** [fetch] "an interdisciplinary journal on bioinformatics and computational biology" and "The
  major focus of the journal is on the molecular and cellular levels of biology". Also "The journal
  also will publish papers that will be of wide interest to the computational community". No
  negative-results statement was found.
- **Fee:** [DOAJ] max APC USD 2,620, with a waiver (OUP developing-countries list). [fetch] notes
  discounts for low- and middle-income countries and a 20% society-member discount.
- **Prior posting:** [fetch] "As an author, you retain the right to make an Author's Original Version
  (preprint) available through various channels."
- **AI writing:** [fetch] disclosure is required in the cover letter and in Methods or
  Acknowledgements. LLMs cannot be authors.
- **Review model:** [fetch] single-anonymised. [DOAJ] gives 8 weeks to publication.
- **Board:** [DOAJ] board URL https://academic.oup.com/bioinformaticsadvances/pages/editorial-board.
  It returned 403 to curl: not read, no claim on names.
- **Indexing:** [fetch] the About page reports a 2025 Clarivate Impact Factor and a Scopus CiteScore,
  so it is in WoS and Scopus by implication. No index list was given.
- **Deciding fact:** biology-first scope with a USD 2,620 APC. It is also the named transfer route
  from ISMB proceedings.

#### F2.8 Journal of Machine Learning Research (JMLR). Journal. JMLR Inc.

- **Fit:** [raw] it seeks "new principled algorithms with sound empirical validation …; experimental
  and/or theoretical studies yielding new insight". No negative-results statement was found.
- **Fee:** [raw] "There are no publication fees associated with this journal".
- **Prior posting:** [raw] "Authors may submit work to JMLR that is already available as a preprint,
  for example on arXiV or personal websites."
- **Review:** [raw] the EIC screens, then an AE and three reviewers. "some papers may take a long time
  to review". No timing figure is given.
- **Board:** [raw] Editors-in-Chief Pradeep Ravikumar (Carnegie Mellon University) and Tong Zhang
  (UIUC), plus action editors.
- **Funding disclosure:** [raw] a 36-month funding and competing-interest disclosure is required.
- **Deciding fact:** free, but the bar is a principled-algorithm or new-insight contribution, and
  review time is open-ended. It is a weaker fit than TMLR for a mixed pre-registered result.
- **Proof URLs:** https://jmlr.org/author-info.html ; https://jmlr.org/editorial-board.html

#### F2.9 Royal Society Open Science. Journal. The Royal Society

- **All royalsocietypublishing.org pages returned 403: not read, no claim on the venue's wording.**
- [DOAJ]: APC max GBP 1,400. Waiver URL: https://royalsocietypublishing.org/rsos/waivers. Single
  anonymous review. Board URL: https://royalsocietypublishing.org/rsos/editorial-board. CC BY. 14
  weeks.
- Its Registered Reports format cannot apply post hoc (F1.5). Whether it has a computer-science or AI
  subject section was not read.

#### F2.10 Patterns. Journal. Cell Press / Elsevier

- **cell.com and sciencedirect.com returned 403: not read, no claim.**
- [DOAJ]: APC max USD 4,900, the highest of all candidates. Waiver: yes (Elsevier). Single anonymous
  review. Board URL: https://www.sciencedirect.com/journal/patterns/about/editors-and-staff. 28 weeks.

#### F2.11 Journal of Data-centric Machine Learning Research (DMLR). Journal. JMLR family

- [raw] "focused on the data aspect of machine learning research". "single-blind review system". EiCs
  are named (Newsha Ardalani, Isabelle Guyon, Merve Gürel, Neil Lawrence, Joaquin Vanschoren, Ce
  Zhang). The latest news item on the home page is dated 2024.07.27.
- **Not a realistic target on scope.** The paper is not a data or dataset contribution.

#### F2.12 Workshops with archival proceedings (ICLR 2027 workshop programme; ICBINB; MLGenX)

- ICLR 2027 workshops [raw]: "Suggested Submission Deadline for Workshop Contributions: 1 Feb 2027".
  Workshops are on April 29–30. The organiser guide [raw] asks workshops to "note the archival
  status of their submissions". Archival status is per workshop, and no list of accepted 2027
  workshops was read.
- ICBINB (negative-results series): the 2026 submit page [fetch] says "The archival status of this
  workshop is still being clarified", "there will always be an option … non-archival track", and
  links PMLR volume 296 as its previous proceedings. **No 2027 edition or call was found. No claim on
  dates.**
- MLGenX (ML for genomics, ICLR): the site still shows the 2026 edition, with no archival statement
  and no 2027 call. **No claim.**
- Workshop papers whose proceedings are non-archival would not be peer-reviewed publications of
  record. They are listed here only because they are explicitly non-conflicting with ICML and TMLR
  (F2.1, F2.2).

### F3. Excluded, with reason

| Venue | Reason for exclusion | Evidence |
|---|---|---|
| ACL 2027 via ACL Rolling Review (ARR deadline 4 Jan 2027) | **Structural, not predatory.** Since Oct 2026 [raw]: "Submissions will only be guaranteed review if they bring a qualified service contributor". Qualification [raw] requires PhD/senior holders to have "at least 2 publications in major CL venues", or industry researchers with a Master's to have "at least 3". A single author with no prior CL papers cannot supply one. ARR does otherwise welcome negative results [raw]: "Both positive and negative results for experimental studies are welcome" | https://aclrollingreview.org/cfp ; https://aclrollingreview.org/qualifications ; https://www.aclweb.org/portal/content/acl-2027-first-call-papers |
| ReScience C | Scope [raw]: it publishes replications of others' work only. "you cannot submit the replication of your own research" | https://rescience.github.io/write/ |
| DMLR | Scope: data-centric ML (F2.11) | https://data.mlr.press/ |
| ICLR 2027 main track | Deadline passed [raw]: "Paper deadline Sep 25, 2026 AOE" | https://iclr.cc/Conferences/2027/CallForPapers |
| COLM 2027, AutoML 2027, MLCB 2027, NeurIPS 2027, Insights-from-Negative-Results 2027 | No 2027 call found on 2026-12-15 ([search] only). No deadline is claimed | — |
| Registered Report tracks (PLOS ONE RR, RSOS RR) | Format mismatch: Stage-1 review precedes results (F1.5) | — |

**Predatory screen.** No candidate shows predatory signals. The seven DOAJ-listed journals (TMLR,
PLOS ONE, Scientific Reports, PeerJ CS, Bioinformatics Advances, RSOS, Patterns) carry DOAJ records
with declared review type and board URLs. Every venue read names its editors or chairs. None promises
acceptance. PLOS ONE publishes a 30.74% acceptance rate and a 30.82% desk-reject rate. No venue on
this list was checked against a Beall-style list, because each is run by a society, a learned
academy, a major publisher, or the JMLR/OpenReview community. That is recorded as a gap, not a
claim.

### F4. Ranked top 5. The deciding fact per venue

1. **TMLR.** No fee at any stage. Acceptance turns on whether "claims … [are] supported by accurate,
   convincing and clear evidence" and on "interest", with novelty and significance explicitly not
   required. Preprints are allowed. CC BY 4.0. Rolling submission.
2. **ICML 2027.** A "Negative Results" contribution type, PMLR proceedings, and no APC. The abstract is
   due 2027-01-14 and the paper 2027-01-22 AOE. Virtual registration is required (price not read).
   OpenReview activation can take two weeks without an institutional email.
3. **PLOS ONE.** "we consider negative and null results", decisions "regardless of novelty", and
   indexing in PubMed, Scopus and WoS. The APC is USD 2,477 [DOAJ] with fee assistance. Median 45 days
   to first decision (H1 2023).
4. **ISMB/ECCB 2027 Proceedings (Bioinformatics).** Deadline 2027-01-14. Fee USD 1,052 with a
   waiver-request route. Medline/ISI indexing. Code is mandatory. Paid in-person presentation is
   required. Fit comes through the Perturb-seq testbed, not the compute-allocation claim.
5. **Scientific Reports.** Validity-not-impact review, a 45-day first-decision target, and WoS/Scopus
   indexing. The APC is USD 2,850 [DOAJ], and waivers are country-list based only.

Next in order, each blocked on something unread: PeerJ CS (lowest declared APC, CS scope, nothing
verified first-hand), JMLR (free, but a higher contribution bar and open-ended review), Bioinformatics
Advances (biology-first scope, USD 2,620).

---

## Open questions

1. **Does a Zenodo/Figshare DataCite deposit count as a "preprint server" posting** under TMLR, ICML,
   PLOS ONE, Scientific Reports and ISMB? No venue's page addresses repositories. It is resolvable only
   by asking each editorial office. ISMB's wording also covers "a personal or employer's website",
   which is the closest analogue.
2. **Anonymisation vs the public record (TMLR, ICML).** Both are double-blind. TMLR forbids linking
   to a named version. The manuscript names the author and links the named repo and Zenodo DOI. What
   counts as sufficient anonymisation when an identical CC BY version is publicly indexed was not
   stated by either venue.
3. **OpenReview with an alumni address.** It is unknown whether alumni.cmu.edu activates immediately
   or goes to moderation (up to two weeks, per ICML). The ICML-suggested account creation date is
   2026-12-31.
4. **ICML 2027 virtual-registration price** and any fee assistance: not read.
5. **PLOS ONE APC and fee-assistance eligibility** on plos.org (403): only the DOAJ figure is known.
6. **Scientific Reports waiver eligibility** for a non-funded author in a non-listed country: not read.
7. **PeerJ CS, RSOS, Patterns, Bioinformatics Advances board pages and policies** (403): board names
   and preprint and AI wording for these are unverified first-hand.
8. **ISCB LLM policy text** (referenced by ISMB 2027) and the **ISMB 2027 registration fee**: not read.
9. **DBLP and Scopus indexing of TMLR and PMLR (ICML)**: DBLP was behind a bot wall, and Scopus was
   not checked. No claim.
10. **ICLR 2027 workshops**: which accepted workshops (announced 2026-12-07) are archival and
    topically relevant (genomics, agents, negative results)? A 2027 ICBINB or MLGenX call was not
    found.
11. **Page length vs format limits.** ICML allows 8 pages plus appendix, and ISMB 9 pages inclusive.
    The manuscript's length was not measured here. The TMLR length policy was not extracted.
12. **Whether the corrections appendix and v0.5.0 supersession** affect any venue's
    "previously published" test: no venue addresses versioned non-peer-reviewed deposits.

---

## Sources

All read 2026-12-15 unless marked otherwise. Tags: [raw] verbatim via curl, [fetch] via the
summarising fetch tool, [DOAJ] API, [search] secondary only.

Manuscript and prior notes (repo):
- `projects/perturb-seq-eval/paper/paper.tex`: abstract (l.60–118), introduction (l.121–206),
  conclusion (l.871–900)
- `projects/perturb-seq-eval/paper/SUBMISSION.md` Part 7 (preprint servers; not redone)
- `research/PUBLISHING_VENUES.md` (headings only; preprint servers; not redone)

TMLR / JMLR / DMLR / ReScience [raw]:
- https://jmlr.org/tmlr/ ; https://jmlr.org/tmlr/editorial-policies.html ;
  https://jmlr.org/tmlr/acceptance-criteria.html ; https://jmlr.org/tmlr/author-guide.html ;
  https://jmlr.org/tmlr/editorial-board.html ; https://jmlr.org/tmlr/ethics.html
- https://jmlr.org/author-info.html ; https://jmlr.org/editorial-board.html
- https://data.mlr.press/
- https://rescience.github.io/write/ ; https://rescience.github.io/faq/ ; https://rescience.github.io/board/

PLOS ONE [raw]:
- https://journals.plos.org/plosone/s/criteria-for-publication
- https://journals.plos.org/plosone/s/preprints
- https://journals.plos.org/plosone/s/journal-information
- https://journals.plos.org/plosone/s/ethical-publishing-practice
- https://journals.plos.org/plosone/s/editorial-and-peer-review-process
- https://journals.plos.org/plosone/static/editorial-board
- Not read (403): https://plos.org/publish/fees/ ; https://journals.plos.org/plosone/s/publication-fees

Scientific Reports / Nature Portfolio [raw]:
- https://www.nature.com/srep/about ; https://www.nature.com/srep/about/aims ;
  https://www.nature.com/srep/about/editorial-process ; https://www.nature.com/srep/open-access ;
  https://www.nature.com/srep/journal-policies/editorial-policies ;
  https://www.nature.com/srep/about/editors ; https://www.nature.com/nature-portfolio/editorial-policies/ai

Bioinformatics Advances [fetch]:
- https://academic.oup.com/bioinformaticsadvances/pages/instructions-to-authors
- https://academic.oup.com/bioinformaticsadvances/pages/About
- Not read (403): https://academic.oup.com/bioinformaticsadvances/pages/editorial-board

ICML 2027 [raw]:
- https://icml.cc/Conferences/2027/CallForPapers ; https://icml.cc/Conferences/2027/Dates ;
  https://icml.cc/Conferences/2027/ContributionTypes ; https://icml.cc/Conferences/2027/AuthorInstructions

ICLR 2027 [raw]:
- https://iclr.cc/Conferences/2027/CallForPapers ; https://iclr.cc/Conferences/2027/CallForWorkshops ;
  https://iclr.cc/Conferences/2027/WorkshopGuidelines ; https://iclr.cc/Conferences/2027/Dates

ISMB/ECCB 2027 [raw]:
- https://www.iscb.org/ismbeccb2027/call-for-submissions/proceedings
- https://easychair.org/cfp/ismbeccb2027

ACL 2027 / ARR [raw]:
- https://www.aclweb.org/portal/content/acl-2027-first-call-papers
- https://aclrollingreview.org/cfp ; https://aclrollingreview.org/dates ; https://aclrollingreview.org/qualifications

Workshops [fetch]:
- https://sites.google.com/view/icbinb-2026/submit
- https://mlgenx.github.io/

DOAJ API [DOAJ] (records last updated 2026-09-17):
- https://doaj.org/api/search/journals/issn:2835-8856 (TMLR)
- https://doaj.org/api/search/journals/issn:1932-6203 (PLOS ONE)
- https://doaj.org/api/search/journals/issn:2045-2322 (Scientific Reports)
- https://doaj.org/api/search/journals/issn:2376-5992 (PeerJ Computer Science)
- https://doaj.org/api/search/journals/issn:2635-0041 (Bioinformatics Advances)
- https://doaj.org/api/search/journals/issn:2054-5703 (Royal Society Open Science)
- https://doaj.org/api/search/journals/issn:2666-3899 (Patterns)
- JMLR (ISSN 1533-7928) returned no DOAJ record.

Secondary only, no claims [search]:
- PLOS ONE fee: https://plos.org/fees/ (snippet)
- PeerJ CS APC conflicts: https://peerj.com/computer-science/faq-cs ; https://www.doaj.org/toc/2376-5992
- ICBINB 2026: https://sites.google.com/view/icbinb-2026
- MLCB 2025 format: https://sites.google.com/view/mlcb2025/submit
- COLM / AutoML / Insights 2027: no call found

Not read (403 / bot wall), no claim: peerj.com (all), royalsocietypublishing.org (all), cell.com and
sciencedirect.com (Patterns), dblp.org (Anubis).
