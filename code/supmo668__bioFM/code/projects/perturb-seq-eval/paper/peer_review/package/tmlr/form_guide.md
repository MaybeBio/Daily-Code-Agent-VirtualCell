# TMLR submission form guide

For the author's Submit on OpenReview (PLAN task 4.2, rule T4.1; CONA-200). Read from TMLR's pages on 2026-12-18;
the form fields read from OpenReview's journal code on 2026-12-19 (CONA-221).
The submission is the author's act: the agent created no account and uploaded nothing.

## The OpenReview form fields

TMLR runs on OpenReview's open-source journal code. Its submission form is defined in `openreview-py`,
`openreview/journal/invitation.py`, `set_submission_invitation`, read on 2026-12-19 at commit
`7490e93deab0650d23abc26e9d7e2887d0882831` (2026-12-04, the last commit to change the file; the file at
`master`, `3475a69597a0f64d7975696d68cb1f61765c0338`, has the same sha256). The capture is
`paper/peer_review/evidence/tmlr/openreview_py-journal_invitation-7490e93-2026-12-19.py.txt` (sha256 `9c06f995…`,
item in `evidence/tmlr/index.yaml`). **The live form is still not read:** TMLR is closed to submissions until
2027-01-04, and the form's pages need a logged-in reader (see "What was tried on 2026-12-18" below).

Source column: the field's key and its limits as `invitation.py` sets them. "Who reads it" is the field's own
`readers` where it sets them, else the submission's: the journal, the action editors and the authors
(`submission_readers`). After that, TMLR's editorial policies say that once the action editor assigns the reviewers
"the paper will become public" (capture `evidence/tmlr/peer_review-2026-12-17.html`); the fields with their own
`readers` stay with them.
The value to enter is the one the author's kit gives (CONA-146 document `tmlr-submission`, revised 2026-12-19).

| Field | Source (`invitation.py`) | Required | Value to enter | Who reads it |
|---|---|---|---|---|
| Title (250 characters at most) | `title`, `maxLength: 250`; TeX formulas allowed | yes | "Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It? A Pre-registered Test on Perturb-seq" (110 characters) | at submission, the journal, action editors and authors; public once reviewers are assigned |
| Abstract (5,000 characters at most) | `abstract`, `maxLength: 5000`, a text area; TeX formulas allowed | yes | `abstract.txt` in this folder (2,929 characters) | at submission, the journal, action editors and authors; public once reviewers are assigned |
| Authors | `authorids`, a profile search ("All authors must have an OpenReview profile"); `authors`, the names, filled from it and hidden | yes | the author's own OpenReview profile only; one author | hidden from reviewers during review (the kit); the code narrows its readers when the journal sets `get_author_submission_readers` |
| PDF (50 MB at most) | `pdf`, a `.pdf` file, `maxSize: 50` | yes | `manuscript.pdf` in this folder | at submission, the journal, action editors and authors; public once reviewers are assigned |
| Submission Type (the submission length) | `submission_length`, a radio labelled "Submission Type"; present only when the journal sets submission lengths (`get_submission_length`) | yes, when shown | the long option: the main content is more than 12 pages (22 in TMLR's count) | at submission, the journal, action editors and authors; public once reviewers are assigned |
| Supplementary Material (ZIP or PDF, 100 MB at most) | `supplementary_material`, `.zip` or `.pdf`, `maxSize: 100`, `optional` | no | `supplementary.zip` (9.1 MB), see the table below | the journal, action editors, reviewers and authors; the field's description says it is visible to reviewers and the public throughout and after the review period |
| Previous TMLR Submission URL | `previous_TMLR_submission_url`, an `https://openreview.net/forum?id=` link, `optional` | no | leave empty (no earlier TMLR submission) | n/a |
| Changes Since Last Submission | `changes_since_last_submission`, 5,000 characters, `optional` | no | leave empty | n/a |
| Competing Interests | `competing_interests`, 5,000 characters; "Enter \"N/A\" if this question isn't applicable" | yes | `statements.yaml` `competing_interests.form_text`: "N/A. The author declares no competing interests." | the journal, action editors and authors only |
| Human Subjects Reporting | `human_subjects_reporting`, 5,000 characters; IRB approval information, "N/A" allowed | yes | `statements.yaml` `human_subjects.form_text`: "N/A. The work involves no human subjects. Its data are public Perturb-seq screens of the K562 cell line (Adamson et al. 2016; Norman et al. 2019)." | the journal, action editors and authors only |

The code can add fields this list does not name: a `track` select when the journal sets tracks, the journal's own
`get_submission_additional_fields`, and a licence choice when the journal offers more than one licence (TMLR's
author guide sets CC BY 4.0 for all submissions). None of them is in the field list the kit gives; a required field
the live form shows that is not in the table above is a stop for the author ("If the form differs" in the kit).

**No field for:** funding, a Broader Impact Statement, or the parallel-submission statement. Funding
(`statements.yaml` `funding`) is not entered; no Broader Impact Statement is needed (`broader_impact`, the author's
answer); the parallel-submission statement (`no_parallel_submission`) is made by submitting under TMLR's editorial
policies, not entered. The language-model statement is the footnote on the first page of the PDF.

### What was tried on 2026-12-18 (the live form)

| What was tried | Result |
|---|---|
| `https://openreview.net/group?id=TMLR` | page drawn by JavaScript; the fetch returned the menu only: **not read** |
| `https://openreview.net/invitation?id=TMLR/-/Submission` | "The Invitation TMLR/-/Submission was not found" for a reader who is not logged in: **not read** |
| `https://api2.openreview.net/invitations?id=TMLR/-/Submission` | HTTP 404 NotFoundError: **not read** |
| `https://api2.openreview.net/notes?invitation=TMLR/-/Submission` (the field names of public submissions) | HTTP 403 ChallengeRequiredError; reported, not retried: **not read** |

The group record `https://api2.openreview.net/groups?id=TMLR` names the submission invitation, `TMLR/-/Submission`.

## What TMLR's pages say the submission must give, and the value to use

Each row cites the page it was read from (captures in `paper/peer_review/evidence/tmlr/`). Where the form asks for
it, enter the value given. A value marked *confirmed* was given or confirmed by the author on the card named; a value
marked *awaits the author* is a draft in `statements.yaml` that the author confirms on the submission card first.

| What TMLR asks for | Source | Value |
|---|---|---|
| Submission PDF made with the TMLR stylefile and template | author guide | `manuscript.pdf` in this folder, built with the TMLR stylefile by the CI job; `manuscript.provenance.yaml` records the build and its sha256. The main body is 22 pages in TMLR's count (21.76 pages; over 12, so the 4-week review timescale). |
| Anonymised submission | author guide | the same `manuscript.pdf`; `check.py anon` (T4.3) passed on it in the CI job. |
| Title | form field `title` (above) | Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It? A Pre-registered Test on Perturb-seq |
| Abstract | form field `abstract` (above) | `abstract.txt`: the `abstract` environment of `paper/paper.tex` with citation marks removed and the generated numbers written out; `check.py package` checks that it is that text and at most 5,000 characters |
| Supplementary material (PDF or ZIP, up to 100 MB, anonymised) | author guide | `supplementary.zip` (9.1 MB): code, run files and pre-registration, built by `scripts/paper/build_supplement.py` and checked by `check.py supplement`. Download it from the CI job's `peer-review-anon-tmlr` artifact, or rebuild it; its sha256 must match `supplementary.yaml`. |
| Authors, each with a complete and active OpenReview profile | author guide; editorial policies (authorship) | the author's own profile; the set of authors cannot change after submission. *Awaits the author.* |
| Competing interests | author guide; form field `competing_interests` (above) | in the form: "N/A. The author declares no competing interests." (`statements.yaml` `competing_interests`, `form_text`). *Confirmed: card cf7ef6a7, 2026-12-18*; the form text adds "N/A.", which the field asks for when nothing applies. |
| Funding | author guide; the form has no field for it | not entered: "This work received no external funding." (`statements.yaml` `funding`). *Confirmed: card cf7ef6a7, 2026-12-18.* |
| Human-subjects reporting (IRB) | author guide; form field `human_subjects_reporting` (above) | in the form: "N/A. The work involves no human subjects. Its data are public Perturb-seq screens of the K562 cell line (Adamson et al. 2016; Norman et al. 2019)." (`statements.yaml` `human_subjects`, `form_text`, a draft). *Awaits the author.* |
| Action editor recommendations | submissions page ("You will receive an email once your submission has been made, asking you to recommend potential Action Editors") | after Submit, by e-mail. *The author's choice.* |
| Broader Impact Statement (required only for work with a significant risk of harm) | author guide; editorial policies | none: not needed, the author's judgement (`statements.yaml` `broader_impact`, a record of the decision, not a text to enter). *Confirmed: card cf7ef6a7, 2026-12-18.* |
| Original contribution, not submitted in parallel to another archival peer-reviewed venue | editorial policies (dual submissions and originality) | `statements.yaml` `no_parallel_submission`, decided by the CTO on the author's delegation (card cf7ef6a7). The form has no field for it: it is made by submitting, not entered. *Awaits the author.* |
| Language-model use, as a footnote on the first page | FAQ | in the manuscript (F43 footnote); `statements.yaml` `language_model_assistance`. *Confirmed: card a956ccd6, 2026-12-18.* |
| Licence (CC BY 4.0 for all submissions; copyright stays with the authors) | author guide | `statements.yaml` `licence`. *Awaits the author.* |

## Before Submit

`uv run python scripts/peer_review/check.py package` and `uv run python scripts/peer_review/check.py anon` both exit 0 (from
`projects/perturb-seq-eval`). Today `package` fails on the items above that are not met.
