

Every "AI for science" project eventually collapses into one of two categories: a demo with a splashy tweet, or a tool that real scientists quietly depend on. Biomni — [snap-stanford/Biomni](https://github.com/snap-stanford/biomni), a general-purpose biomedical AI agent — sits firmly in the second category, and the reason is not the architecture. It's the people. The contributor roster here reads like a Stanford Medicine–CS joint faculty meeting crossed with an unusually diligent open-source community, and that hybrid is worth understanding before you judge the code.

According to [Stanford News' profile of Biomni](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist), the project — published in *Science* with Jure Leskovec as senior author — is already used by **more than 10,000 labs**, making it what Stanford claims is the most widely used AI co-scientist system in biomedicine. Projects with that kind of adoption tend to have interesting maintainer stories. This one does.

## The Core Team at a Glance

| Contributor | Role in Biomni | Background & Notable Work |
|---|---|---|
| [Kexin Huang](https://www.kexinhuang.com) | Lead maintainer, co-first author, merge authority | Stanford PhD (Leskovec lab); creator of [Therapeutics Data Commons](https://tdcommons.ai/team); co-author of GEARS (*Nat. Biotech.*) |
| Serena Zhang | Co-first author, graduate student | Stanford; protocols, data lake, and pipeline work |
| Hanchen Wang | Co-first author, postdoc | Stanford postdoctoral scholar |
| [Yuanhao Qu](https://x.com/YuanhaoQ) | Co-author, know-how contributor | Stanford Cancer Bio PhD (best thesis award); co-founder & President of [Phylo Bio](https://x.com/YuanhaoQ); CRISPR-GPT, AutoScreen |
| [Andrew Su](https://www.scripps.edu/newsandviews/e_20130128/su.html) | External maintainer-grade contributor | Professor at Scripps Research; creator of BioGPS and the Gene Wiki |
| Ricardo Pinho | External contributor | openFDA tooling fixes, AI-pair-programmed |
| Faculty bench | Senior authors | Leskovec (CS), Michael Snyder, Le Cong (Medicine), Aviv Regev (Genentech/Arc), Matthew Wheeler, Jonathan A. Bernstein (clinical) |

## Kexin Huang: The Repeat Founder of Research Infrastructure

If you've used biomedical ML tooling in the last five years, you've probably touched Kexin Huang's work without knowing it. His [personal site](https://www.kexinhuang.com) reads like a checklist of the field's shared infrastructure: [Therapeutics Data Commons](https://tdcommons.ai/team) (Nature Chemical Biology & NeurIPS), GEARS for gene perturbation prediction (a *Nature Biotechnology* cover story), a clinician-centered drug repurposing foundation model in *Nature Medicine*, and graph ML work spanning NeurIPS spotlights on conformalized GNNs to co-organizing the inaugural Learning on Graphs conference and the AI for Science workshops at ICML and NeurIPS.

He did his PhD under [Jure Leskovec](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist) at Stanford, recently graduated, and — per Stanford News — now "heads a startup to bring this technology to market." The commit history tells you everything about his maintainer style: Huang merges essentially everything, from [PR #373's openFDA parameter fix](https://github.com/snap-stanford/Biomni/commit/77488682d7f687486742a19f5177a1ea37cfb698) to [adding Addgene/ThermoFisher protocols](https://github.com/snap-stanford/Biomni/commit/400c1f366b96a35ca253e13c9b06c5076af41d65). This is the classic "TPM-as-maintainer" pattern: one person with commit authority over a wide academic-industrial surface area. It works, but it's also a bus-factor warning sign for a repo this central.

His own words in the Stanford piece are telling: *"Biomni is my first research project that has gained wide use by real biologists. To have that impact on how biologists are doing their work has been rewarding."* That's a data-infrastructure person discovering product-market fit, and the repo reflects the same instinct — heavy on curation, licenses, and attribution (see the EvE Bio [license correction in issue #369](https://github.com/snap-stanford/Biomni/issues/369), handled promptly).

## The Co-First Authors: Serena Zhang, Hanchen Wang, Yuanhao Qu

The Biomni paper lists three co-first authors: **Serena Zhang**, **Hanchen Wang**, and **Yuanhao Qu**. Serena Zhang is a Stanford graduate student (also credited alongside Ryan Li and Gavin Li as contributing grad students in the [Stanford News piece](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist)); Hanchen Wang is a postdoctoral scholar. In the repo you can trace Serena Z's fingerprints directly — the [Addgene and Thermo protocols addition](https://github.com/snap-stanford/Biomni/commit/6603b4aa43694d2a2eb8565c484c16264dc68daf) that extends the environment with real lab-supplier protocols.

Yuanhao Qu is the most formally "biologist" of the CS-heavy crew, and his trajectory is worth noting. His [X profile](https://x.com/YuanhaoQ) describes him as *"Co-founder & President @phylo_bio. ex-Stanford Cancer Bio PhD. Building AI for biologists."* He won the **Stanford Cancer Biology Denise A. Chan Best Thesis Award**, and his thesis work included CRISPR-GPT and AutoScreen — AI systems for designing CRISPR screens and target discovery, which is precisely the domain where his Biomni contribution lands: the [sgRNA design know-how document](https://github.com/snap-stanford/Biomni/commit/e875ed42f89892f67d0ba8bd03a1f37729851725) feeding the agent's know-how retrieval library. He has also since shipped Biomni Lab capabilities through Phylo, including chemistry tooling. In other words: Biomni is increasingly a founder pipeline, not just a paper artifact.

```mermaid
timeline
    title Contributor Milestones
    2022 : Huang co-organizes LoG conference : AI for Science workshops at ICML & NeurIPS
    2024 : GEARS on Nature Biotechnology cover : TDC ecosystem matures
    2025 : Biomni preprint (May, bioRxiv) : A1 agent + E1 environment open-sourced : Qu adds sgRNA know-how : Su fixes Gradio compat : Western blot ROI tools merged
    2026 : Science publication (July) : 10,000+ labs reported using Biomni : Pinho lands openFDA fixes (Nov) : Huang graduates, heads startup
```

## The Faculty Bench: Why This Agent Has Domain Legs

Biomni's senior author list is the reason a general-purpose agent can plausibly reason about GWAS, CRISPR delivery, and cardiology patients without embarrassing itself. Jure Leskovec (SNAP lab) brings the graph/agent ML pedigree; **Michael Snyder** (Stanford Genetics) and **Le Cong** (pathology & genetics, CRISPR) ground it in wet-lab and genomics reality; **Aviv Regev** (Genentech, Arc Institute) connects it to industrial drug discovery; and clinicians **Matthew Wheeler**, **Jonathan A. Bernstein**, and genetic counselor **Jennefer N. Carter** make the clinical-reasoning tasks non-toy. Leskovec's [quoted framing in Stanford News](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist) — *"If you think of an agent as a carpenter, a carpenter without tools is just a carpenter who can talk"* — is the design thesis, and the faculty bench is why the toolbox is credible. This is the structural advantage Biomni has over VC-built "co-scientist" startups: actual geneticists and cardiologists reviewed the tool descriptions.

## The External Contributors: The Interesting Part

Here's where Biomni's contributor story gets genuinely notable, and slightly unusual. Look at two recent merges:

**Andrew Su** — professor at [Scripps Research](https://www.scripps.edu/newsandviews/e_20130128/su.html), PhD under Peter Schultz, creator of BioGPS and the Gene Wiki (the project that seeded 10,000+ human gene articles on Wikipedia, viewed ~4 million times a month), and a decades-long evangelist for crowdsourced biology — submitted a [Gradio 6.x compatibility fix](https://github.com/snap-stanford/Biomni/commit/c73eb050597f566c14f6313b1920c65d668db3aa). A scientist whose entire career is about lowering friction for biologists fixing a demo-breaking dependency pin is exactly the right kind of contributor for this repo. The commit message, however, ends with: *"🤖 Generated with Claude Code. Co-Authored-By: Claude Sonnet 4.5."*

**Ricardo Pinho** shipped the more substantive fixes: [query_openfda silently ignoring documented search/sort/skip parameters](https://github.com/snap-stanford/Biomni/commit/768a136bbd194c6f25d4a6d3e84517d16e20c651) — meaning *"a search for one drug returned reports about all drugs"* — and [correcting FDA serious-outcome counting](https://github.com/snap-stanford/Biomni/commit/54db275162693504307a7d2d5098ef1ec6a39d72), which was reading `patient.patientdeath` fields that openFDA rarely populates, systematically undercounting deaths and hospitalizations. Both commits carry `Co-Authored-By: Claude Opus 5.5` with Claude session links.

Other external contributions: **nevergreendd** added [Western blot ROI detection tools](https://github.com/snap-stanford/Biomni/commit/615dab53cadf9855414907eb02122a933cefa5ad) (pixel-distribution analysis, band finding), and a steady stream of audit-grade issue reports arrives from outside the lab — including a vendor (Parallel) politely [proposing MCP search integration](https://github.com/snap-stanford/Biomni/issues/368) with the disclosure *"I work at Parallel,"* and anonymous auditors reporting [an API key printed in full at init](https://github.com/snap-stanford/Biomni/issues/366), a [retry loop that crashes with UnboundLocalError on first failure](https://github.com/snap-stanford/Biomni/issues/364), and a [config field mismatch in get_llm](https://github.com/snap-stanford/Biomni/issues/362) complete with minimal reproductions.

Two observations, offered critically but constructively:

1. **AI-assisted contributions are now a material part of the maintenance model.** Multiple merged fixes are explicitly Claude co-authored, and the audit-style issues read like they were produced by systematic static analysis or agentic code review. That's efficient and transparently disclosed — credit where due — but the flip side is visible in [issue #380](https://github.com/snap-stanford/Biomni/issues/380): an openFDA tool schema whose parameter descriptions give the model no format hints at all. The bugs being fixed by AI pair-programming are largely the same class of bugs a reviewer would have caught if the tool-schema surface had design review behind it. Curation-at-speed trades against review depth.
2. **The quality bar for outside contributions is remarkably high** — reproductions, regression tests, license citations. The [E2 call for contributors](https://github.com/snap-stanford/biomni) formalizes this: 10+ significant integrated tool contributions earn co-authorship on the upcoming paper. That's a real incentive, and it's also how you get tool authors like nevergreendd contributing wet-lab-relevant capabilities (image-based blot analysis) rather than yet another wrapper API.

## The Honest Critique

What's the weakness in this contributor structure? Concentration. Huang merges nearly everything; the co-first authors are early-career; and several have already spun out or joined startups (Phylo, Huang's unnamed venture). Biomni is a university project behaving like a fast-moving product, sustained by one merge authority plus an AI-augmented contributor long tail. The 10,000-lab adoption number from [Stanford News](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist) is impressive precisely because that support structure is thin by commercial standards. If you're adopting Biomni for serious work, the contributor roster is simultaneously the best and the riskiest thing about it: world-class domain review, founder-grade energy, and a bus factor you should plan around.

That said, few biomedical AI projects can claim a contributor list where a Gene Wiki pioneer, a cancer-biology thesis award winner, a TDC founder, and a Stanford geneticist all touch the same commit history. The people *are* the moat here — the open question is whether the pipeline (see [Contributing New Tools](24-contributing-new-tools)) can industrialize before the founding cohort's attention moves on.