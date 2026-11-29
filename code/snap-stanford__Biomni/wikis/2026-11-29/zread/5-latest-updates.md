

If you track [snap-stanford/Biomni](https://github.com/snap-stanford/Biomni) only through the occasional release tag, you're missing the more interesting story: the repository's recent history is a case study in how a fast-growing "biomedical AI agent" project transitions from research demo to maintained infrastructure. Below is a structured rundown of what has landed recently, what it means, and where the project is heading next.

## At a Glance

| Date | Update | Reference | Why It Matters |
|---|---|---|---|
| 2026-11-14/16 | openFDA tool: direct params now actually sent | [#373](https://github.com/snap-stanford/Biomni/commit/77488682d7f687486742a19f5177a1ea37cfb698), [commit 768a136](https://github.com/snap-stanford/Biomni/commit/768a136bbd194c6f25d4a6d3e84517d16e20c651) | A search for one drug previously returned reports about **all drugs** |
| 2026-11-14/16 | FDA serious-outcome statistics corrected | [#372](https://github.com/snap-stanford/Biomni/commit/a8b5f348ba2acf9cc68db9ebec48803b357bf26a), [commit 54db275](https://github.com/snap-stanford/Biomni/commit/54db275162693504307a7d2d5098ef1ec6a39d72) | Serious outcomes were systematically **undercounted** |
| 2026-01-15 | Western blot ROI detection tools merged | [PR #266](https://github.com/snap-stanford/Biomni/commit/615dab53cadf9855414907eb02122a933cefa5ad) | First-class image-analysis tooling for a core wet-lab assay |
| 2026-01-15 | Addgene/Thermo protocols added to Know-How | [PR #259](https://github.com/snap-stanford/Biomni/commit/400c1f366b96a35ca253e13c9b06c5076af41d65) | Protocol grounding for bench workflows |
| 2026-01-15 | Gradio 6 compatibility fix merged | [PR #268](https://github.com/snap-stanford/Biomni/commit/c41cae53ff8f367034008262faafa903717fb589) | `launch_gradio_demo()` works again on current installs |
| 2025-11-05 | sgRNA design know-how added | [commit e875ed4](https://github.com/snap-stanford/Biomni/commit/e875ed42f89892f67d0ba8bd03a1f37729851725) | Retrieval-ready gene-editing expertise |

## The Timeline

```mermaid
timeline
    title Biomni Recent Activity
    Nov 2025 : sgRNA design know-how added
             : Know-How merges (#252, #256)
             : Addgene/Thermo protocols authored
    Dec 2025 : Western blot ROI tools (analyze_pixel_distribution, find_roi_from_image)
             : Gradio 6 compatibility fix (Andrew Su)
    Jan 2026 : Batch merge of PRs #259, #253, #266, #268
             : pre-commit autoupdates (ruff, biomejs)
    Jul 2026 : Stanford News covers Science paper; 10,000+ labs
    Oct 2026 : Bug reports on config/API key handling
             : Parallel Search MCP proposal (#368)
    Nov 2026 : openFDA accuracy fixes merged (#372, #373)
             : Follow-up schema documentation issue (#380)
```

## The openFDA Accuracy Overhaul: The Fix That Matters Most

The headline event of this update cycle is the pair of openFDA fixes merged on November 16, 2026. The [first fix](https://github.com/snap-stanford/Biomni/commit/768a136bbd194c6f25d4a6d3e84517d16e20c651) by Ricardo Pinho is blunt about the bug's severity:

> "The documented direct parameters were accepted but never sent, so a search for one drug returned reports about all drugs."

Read that again. `query_openfda` accepted `search`, `sort`, `count` and `skip` parameters per its own documentation, then **silently dropped them on the wire**. For an agent marketed as doing pharmacovigilance-grade database work — the [openFDA drug adverse events endpoint](https://open.fda.gov/apis/drug/event/) is one of its flagship integrations — this is the worst class of bug: the tool doesn't fail, it just returns confidently wrong results. An agent reasoning over unfiltered adverse event reports would happily draw conclusions from data it never intended to query.

The [companion fix](https://github.com/snap-stanford/Biomni/commit/54db275162693504307a7d2d5098ef1ec6a39d72) addresses statistics correctness: `_generate_fda_statistics` was reading `patient.patientdeath`/`lifethreatening`/`hospitalization` fields, which "openFDA reports almost never carry," and now reads the report-level `seriousness*` flags instead. Serious outcomes were undercounted — the kind of bias that, if it leaked into a safety signal analysis, would point in the *reassuring* direction. Both fixes were merged by Kexin Huang as [PR #373](https://github.com/snap-stanford/Biomni/commit/77488682d7f687486742a19f5177a1ea37cfb698) and [PR #372](https://github.com/snap-stanford/Biomni/commit/a8b5f348ba2acf9cc68db9ebec48803b357bf26a).

Two meta-observations worth making:

1. **The fixes are AI-authored.** Both commits carry `Co-Authored-By: Claude Opus 5.5` with a Claude Code session link. An open-source *agent* project now being maintained partly *by* agents is not a novelty anymore, but it's notable how normalized this has become in the commit log — the Gradio fix (below) was similarly generated with Claude Code. The tooling ecosystem is eating its own dog food.
2. **The fix surfaced a documentation gap, not just a code gap.** Issue [#380](https://github.com/snap-stanford/Biomni/issues/380) (filed against the merge commit `77488682`) shows the tool's *schema descriptions* — the text the LLM actually reads — still say only "Search parameters mapping" with no indication of the `{field: term}` shape or the exact-phrase quoting the implementation expects. The reporter's point is sharp and correct: the model "has to guess," and guesses manifest as malformed queries or the agent falling back to hand-built URLs. Fixing the wire format without fixing the prompt-facing contract leaves half the bug in place.

## Wet-Lab Capabilities: Image Tools and Protocol Know-How

The December 2025–January 2026 wave pushed Biomni deeper into bench science. Contributor nevergreendd added [analyze_pixel_distribution and find_roi_from_image tools](https://github.com/snap-stanford/Biomni/commit/06760387470ba132ff7e2fd1d2cc17e57edf73fa) — Western blot ROI detection — merged as [PR #266](https://github.com/snap-stanford/Biomni/commit/615dab53cadf9855414907eb02122a933cefa5ad) on January 15, 2026. This is the project's quiet pivot from "query databases" toward "interpret experiments": densitometry and region-of-interest analysis on blot images is exactly the tedious, judgment-adjacent legwork the project claims to eliminate.

On the knowledge side, Serena Z contributed [addgene/thermo protocols](https://github.com/snap-stanford/Biomni/commit/6603b4aa43694d2a2eb8565c484c16264dc68daf), merged as [PR #259](https://github.com/snap-stanford/Biomni/commit/400c1f366b96a35ca253e13c9b06c5076af41d65), and Yuanhao Qu added the [sgRNA_design know-how document](https://github.com/snap-stanford/Biomni/commit/e875ed42f89892f67d0ba8bd03a1f37729851725) back in November 2025. These land in the Know-How Library that the A1 agent retrieves at query time — the README's open call for community protocol contributions appears to be working, and the [Biomni-E2 call for contributors](https://github.com/snap-stanford/Biomni) (with co-authorship on the next paper as an incentive) is the expansion strategy for it.

The same January batch also resolved a long-standing packaging annoyance: Andrew Su's [Fix Gradio version compatibility issue](https://github.com/snap-stanford/Biomni/commit/c73eb050597f566c14f6313b1920c65d668db3aa), merged as [PR #268](https://github.com/snap-stanford/Biomni/commit/c41cae53ff8f367034008262faafa903717fb589). Gradio 6.0 removed the `type="messages"` Chatbot parameter, breaking `launch_gradio_demo()` with a `TypeError` for anyone on current Gradio. The fix pins the optional dependency to `gradio>=5.0,<6.0` (install via `pip install "biomni[gradio]"`). Pragmatic, if slightly fragile — version pins are how these things get fixed, and also how they rot. The repo's maintenance hygiene otherwise looks healthy: [pre-commit autoupdates](https://github.com/snap-stanford/Biomni/commit/72600f0ddd9204bda3df9a1e64042ad473c81f03) keep ruff at v0.14.11 and biomejs at v2.3.10 without human intervention.

## What's Queued Next

Three threads in the tracker are effectively the public roadmap right now:

- **Query integrity beyond FDA.** The [query_pubmed broadening issue](https://github.com/snap-stanford/Biomni/issues/374) documents that literature searches silently retry with words dropped — a `[Title]`-scoped query degrading into a general topic search with no annotation in the output. The reporter has a PR ready. Given that the Stanford announcement bills Biomni as providing "full citations and tracking of its work," silent query broadening is a direct contradiction of the project's own traceability promise; expect this fix soon.
- **External tool integrations.** A [Parallel Search MCP proposal](https://github.com/snap-stanford/Biomni/issues/368) — filed by a [Parallel](https://docs.parallel.ai/integrations/mcp/search-mcp) engineer — proposes free, opt-in web search and page fetching via the MCP registry, coordinated with the ongoing HTTP transport work in #357. MCP integration is clearly the current extensibility surface of choice.
- **Config-path correctness.** Small but real bugs landed in October on the configuration layer ([get_llm field mismatch](https://github.com/snap-stanford/Biomni/issues/362), a [retry loop `UnboundLocalError`](https://github.com/snap-stanford/Biomni/issues/364), and an [unmasked API key in init output](https://github.com/snap-stanford/Biomni/issues/366)) — all with reproductions and proposed one-line fixes attached. The API key printout is the one I'd treat as urgent: initialization logs are exactly the artifact people paste into issues and screenshots.

## The Bigger Picture

Context matters for interpreting this activity. Stanford's July 2026 profile, [Meet Biomni – an AI-powered biomedical co-scientist](https://news.stanford.edu/stories/2026/07/biomni-ai-powered-biomedical-co-scientist), reports the system paper in *Science*, adoption by "more than 10,000 labs," and that Kexin Huang — the former Leskovec-lab PhD student who leads the project — is now taking the technology to market via a startup. The environment has grown to 150 tools, 105 software packages, and 59 databases across all 25 bioRxiv subdomains, per [biomni.stanford.edu](https://biomni.stanford.edu).

That trajectory explains the shape of the recent commit log: fewer shiny features, more contract corrections. When a tool is a research artifact, a silently ignored parameter is a bug report. When 10,000 labs route pharmacovigilance queries through it, it's a correctness liability. The November openFDA fixes, the pending PubMed integrity PR, and the schema-documentation debate in [#380](https://github.com/snap-stanford/Biomni/issues/380) are all the same theme — **making the agent's tool layer honest** — executed at three different layers: wire format, statistics, and prompt-facing descriptions.

One caveat worth keeping in view: the README notes the open-source release "was frozen as of April 15 2025, so it differs from the current web platform." What you get from `pip install biomni` and what the [web interface](https://biomni.stanford.edu) serves are not the same artifact, and the pace of these fixes suggests the gap only widens.

**Bottom line:** the last twelve months show Biomni maturing in the least glamorous but most necessary way — auditing its own tool contracts, fixing silent data-flow bugs, and letting community contributions (including AI-co-authored ones) fill the wet-lab capability gaps. If the project sustains this discipline as it commercializes, the recent bug class — tools that accept parameters and quietly ignore them — becomes the kind of war story you tell about the early days. Watch the resolution of [#380](https://github.com/snap-stanford/Biomni/issues/380) as the test case: it's the first follow-up asking whether the fix momentum extends to the unglamorous schema text the model actually reads.