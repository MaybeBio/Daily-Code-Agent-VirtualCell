<!--
Draft cover letter for the TMLR submission (C4, rule T4.1; CONA-200). TMLR's pages ask for no cover letter; this is
for the author to send or leave out. It is written to stay anonymous (no name, affiliation or link to a named
version), so it can go with the double-blind submission. Every sentence is in the author's name. The sentence on
language-model use matches the footnote the author confirmed on card a956ccd6 on CONA-146 (2026-12-18); the rest of
the letter AWAITS THE AUTHOR'S CONFIRMATION on the submission card.
-->

Dear Editors-in-Chief,

Please consider the enclosed manuscript, "Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It?
A Pre-registered Test on Perturb-seq", for publication in Transactions on Machine Learning Research.

The manuscript asks whether the confidences that a group of language-model agents state while they propose,
critique and vote predict how hard a task is, which would let such a system spend more compute only where it is
needed. It reports a pre-registered test on Perturb-seq response prediction: five hypotheses, their criteria and
the estimator were fixed before any data of the run existed, and every amendment is listed in the manuscript. Four
of the five hypotheses are supported and the cross-dataset transfer hypothesis is not. The manuscript also explains
why the supported ranking result does not show that confidence anticipates difficulty: from the second round on,
each prompt carries the previous round's held-out error.

We submit to TMLR because its criterion is whether the claims are supported by convincing evidence, which is the
question a pre-registered study with a partly negative result is built to answer.

Earlier versions of the manuscript are on public archive servers; in line with the author guidelines, the
submission does not link to them. The use of language models in the work is stated in a footnote on the first page.
The code, run files and pre-registration are provided as anonymised supplementary material.

Sincerely,
The authors
