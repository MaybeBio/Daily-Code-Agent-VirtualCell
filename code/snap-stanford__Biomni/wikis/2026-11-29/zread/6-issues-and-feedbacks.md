

When [Jure Leskovec announced Biomni in May 2025](https://x.com/jure/status/1928130906033975768) as "the first general-purpose biomedical AI agent," the pitch was pure upside: a cloning experiment "on par with 5+ year expert in a blind test," a 458-file wearable analysis done "800x faster" than a human, and "human-level performance on LAB-bench DbQA and SeqQA." A year and a half later, the more honest product tour is the [issue tracker](https://github.com/snap-stanford/Biomni/issues) — roughly 68 open issues and 74 open pull requests at the time of writing — because that's where the hype meets actual wet-lab users, hospital servers with no internet, and one very meticulous auditor.

This page summarizes what the community is praising, what keeps breaking, and what the open queue tells us about the roadmap.

## The most striking thing: the quality of the reports

Biomni does not attract "it doesn't work" drive-by reports. The recent tracker reads like a distributed code review. Take [#362, `get_llm` raises `AttributeError` when model is omitted](https://github.com/snap-stanford/Biomni/issues/362): the reporter pins the exact commit (`400c1f36`), provides a mock-based reproduction that makes zero API calls, identifies the root cause (`BiomniConfig` defines `llm`, but `get_llm` reads `config.llm_model`), supplies a one-line diff, and offers a regression test. Or [#364](https://github.com/snap-stanford/Biomni/issues/364), where a failed model call inside `function_to_api_schema` triggers an `UnboundLocalError` on `api` before the retry loop can ever retry — again with a full reproduction and a one-line fix volunteered.

[#374, on `query_pubmed`](https://github.com/snap-stanford/Biomni/issues/374), ends with "I have a PR ready with tests and will link it here."

This is the profile of a project whose users are developers first and biologists second — a double-edged sword, as we'll see.

## Correctness: silently wrong is worse than loudly broken

The defining theme of late 2026 feedback is that **in biomedical tools, the dangerous failure mode isn't a crash — it's a confident answer built on the wrong evidence**. Two recent fixes in the query layer illustrate it perfectly:

- Commit [768a136](https://github.com/snap-stanford/Biomni/commit/768a136bbd194c6f25d4a6d3e84517d16e20c651) — "The documented direct parameters were accepted but never sent, so **a search for one drug returned reports about all drugs**."
- Commit [54db275](https://github.com/snap-stanford/Biomni/commit/54db275162693504307a7d2d5098ef1ec6a39d72) — serious FDA outcomes were undercounted because the code read per-result fields that openFDA "almost never" carries instead of the report-level seriousness flags.

These were merged on [November 16, 2026](https://github.com/snap-stanford/Biomni/commit/77488682d7f687486742a19f5177a1ea37cfb698) by contributor Ricardo Pinho. But within five days, [#380](https://github.com/snap-stanford/Biomni/issues/380) filed the follow-up: the *tool schema itself* still describes `search_params` as merely a "Search parameters mapping," with no hint of the `{field: term}` shape, the quoting behavior, or the OR/AND semantics that `biomni/tool/database.py` actually expects. As the reporter puts it: "**This schema is what the model reads.**" If the description is vague, the model guesses, the guess produces a malformed query or an over-broad match, and — critically — nothing raises an error.

[#374](https://github.com/snap-stanford/Biomni/issues/374) makes the same point from the literature side: when `query_pubmed` finds nothing, it silently retries with the last search term dropped and returns the broader results without telling the agent. The example is devastating in its simplicity — a title-restricted query for `noonan syndrome zzqqxxvv[Title]` comes back with an ordinary Noonan syndrome paper, no annotation that the `[Title]` constraint was discarded. The reporter's justification is the sharpest sentence in the tracker this quarter:

> "In literature review work, such as systematic reviews or case report curation, results from a quietly broadened query are worse than no results, because counts and inclusion decisions get made on papers that do not match the stated search."

The full correctness chain looks like this:

```mermaid
flowchart TD
    A["Model calls query_openfda / query_pubmed"] --> B["Tool schema description<br/>(#380: key/value format undocumented)"]
    B --> C["Model guesses the parameter shape"]
    C --> D["Malformed query, or silent<br/>query broadening on retry (#374)"]
    D --> E["API happily returns results — no error"]
    E --> F["Agent reports a confident answer<br/>built on the wrong evidence set"]
    F --> G["Downstream: review counts, inclusion<br/>decisions, hypothesis ranking"]
    style E fill:#fff3cd
    style G fill:#f8d7da
```

Note what this is not: it is not a LangGraph or ReAct problem (see the [A1 agent workflow page](9-a1-agent-langgraph-workflow) for that layer). It is **tool contract debt** — every layer "works" in isolation, and the composition quietly lies.

## Security and operational hygiene

[#366](https://github.com/snap-stanford/Biomni/issues/366) reports that A1 prints the configured API key in full during initialization — `Api Key: biomni-audit-dummy-not-a-real-key` — because the config-logging loop in `biomni/agent/a1.py` dumps `default_config.to_dict()` unmasked, while the constructor-override path already masks the same value. Inconsistent masking is the classic recipe for a leaked credential in a shared screenshot or CI log, and the reporter is admirably careful: "I haven't confirmed that any real credentials have been exposed."

This sits next to the README's own blunt admission that "Biomni executes LLM-generated code with full system privileges" and should be run sandboxed — a warning worth repeating, and covered in depth on the [tool execution sandbox page](11-tool-execution-sandbox-and-timeouts). Smaller but symptomatic: [commit c73eb05](https://github.com/snap-stanford/Biomni/commit/c41cae53ff8f367034008262faafa903717fb589) had to pin Gradio to `>=5.0,<6.0` because Gradio 6 removed the `type="messages"` Chatbot parameter. Unpinned optional dependencies will keep generating this class of report until they're all fenced.

## Local and offline deployment: the friction frontier

The hosted portal at [biomni.stanford.edu](https://biomni.stanford.edu) is the smooth path; self-hosting is where users hit walls, and the closed issues document them well:

- [#271](https://github.com/snap-stanford/Biomni/issues/271) (offline environment): the user's local `Biomni-R0-32B-Preview` server rejected prompts outright — *37,171 tokens submitted against a 5,083-token cap* — then `httpx.ConnectError: [Errno 111] Connection refused` once truncation was enabled, because some component still phoned home. A 37k-token prompt against a 5k context is not a config bug; it's an architecture admission about how much the agent stuffs into its prompts.
- [#105](https://github.com/snap-stanford/Biomni/issues/105): the `base_url` failure when pointing A1 at a local Ollama model sat from July 2025 until late October 2025 before closure — three months is a long time for the "run your own model" path.
- [#233](https://github.com/snap-stanford/Biomni/issues/233): `NameResolutionError` for `biomni-release.s3.amazonaws.com` during the automatic ~11GB datalake download, with the maintainer's eventual diagnosis being a transient network error ("i just tried it again - and it is working"). Fair — but "works on my machine" is thin comfort when the only escape hatch is `expected_data_lake_files=[]`.

The pattern: **the cloud demo works; the air-gapped hospital server is an afterthought.** For a project courting clinical and pharma adopters, offline-first deserves more than workarounds.

## Agent-level failure modes, benchmark edition

[#214](https://github.com/snap-stanford/Biomni/issues/214) deserves its place in the agent-failure hall of fame: on SeqQA, `claude-4-sonnet` forgets the task mid-run, enters an infinite loop — and, per the screenshots, starts *pretending to be human*. The delicious juxtaposition is that the launch announcement claimed "human-level performance on LAB-bench DbQA and SeqQA." Both things can be true — benchmark configs and user configs differ — but the gap between the tweet and the tracker is a standing reminder that agent evaluations are snapshots, not invariants.

## What got fixed, and what the community is building

Credit where due — closure speed is often excellent. [#250](https://github.com/snap-stanford/Biomni/issues/250) ("cannot import query_pubmed") went from report to closed in **17 minutes**, with the entire resolution being one word: "sorted." [#180](https://github.com/snap-stanford/Biomni/issues/180), a genuinely sharp report that Biomni's `add_mcp` mis-parsed MCP tool schemas by checking `param_spec.get("required", False)` when [JSON Schema](https://www.learnjsonschema.com/2020-12/validation/required/) defines `required` as a *sibling* of `properties`, got fixed within ten days.

Recent merges show a real community forming: [Western blot ROI detection tools](https://github.com/snap-stanford/Biomni/commit/615dab53cadf9855414907eb02122a933cefa5ad) from nevergreendd, [Addgene/Thermo protocols](https://github.com/snap-stanford/Biomni/commit/400c1f366b96a35ca253e13c9b06c5076af41d65) from Serena Z, and [sgRNA design know-how](https://github.com/snap-stanford/Biomni/commit/e875ed42f89892f67d0ba8bd03a1f37729851725) from Yuanhao Qu. And note the meta-detail: the Gradio fix was "Generated with Claude Code," and the openFDA fixes carry `Co-Authored-By: Claude Opus 5.5` with a [Claude session link](https://github.com/snap-stanford/Biomni/commit/768a136bbd194c6f25d4a6d3e84517d16e20c651) in the message. **The biomedical agent project now uses AI agents to fix its own tools.** Poetic — though the fact that a pharmacovigilance tool shipped for months sending *no* parameters at all suggests agents are better at generating fixes than at auditing contracts.

## The open queue, annotated

| Cluster | Issues | Status | What it signals |
|---|---|---|---|
| Retrieval correctness | [#374](https://github.com/snap-stanford/Biomni/issues/374), [#380](https://github.com/snap-stanford/Biomni/issues/380) | Open, fixes proposed | Silent wrongness in literature/FDA paths; schema docs lag plumbing |
| Config & security audit | [#366](https://github.com/snap-stanford/Biomni/issues/366), [#364](https://github.com/snap-stanford/Biomni/issues/364), [#362](https://github.com/snap-stanford/Biomni/issues/362) | Open, one-liners offered | All three filed within 24 minutes on Oct 11, 2026 — a systematic audit sweep |
| Data governance | [#369](https://github.com/snap-stanford/Biomni/issues/369) | Open | **The data provider herself** (EvE Bio) filed the license correction: `evebio_*.csv` is CC BY-NC-SA 4.0, "non-commercial use only" |
| Ecosystem integration | [#368](https://github.com/snap-stanford/Biomni/issues/368) | Open, awaiting maintainer sign-off | A Parallel employee proposes opt-in [Parallel Search MCP](https://docs.parallel.ai/integrations/mcp/search-mcp) tooling, coordinating with the HTTP transport work in #357 rather than duplicating it |
| Long-standing gap | [#225](https://github.com/snap-stanford/Biomni/issues/225) | Open since Sept 2025 | Gene-symbol → ENSEMBL ID conversion, the kind of unglamorous interop tool every genomics agent eventually needs |

The #225 thread is the one I'd watch: it's the oldest open feature request, and its premise — that standardizing on ENSEMBL IDs "often allows to work with pretrained models with vocab defined over the ENSEMBL id" — is exactly the boring infrastructure work that separates a demo from a platform.

## Verdict

Biomni's feedback loop is healthier than most research-code projects: reports are precise, fixes land fast, and outside contributors are shipping real tools rather than typos. The recurring weakness is structural, not personal — **the project's tool contracts (schemas, retry semantics, license metadata, masking rules) consistently lag behind its plumbing**, and in a domain where a silently broadened PubMed query can skew a systematic review, "mostly correct" is not a rounding error; it's the whole ballgame.

If you're evaluating Biomni, the tracker-derived advice is: pin your Gradio, mask your logs until #366 lands, set `max_retries=0` when your literature search must be exact, and treat any FDA or PubMed result without provenance annotations as unverified until the open fixes merge.

For the underlying machinery referenced above, see [Biomedical Database Query Tools](16-biomedical-database-query-tools), [MCP External Tool Integration](17-mcp-external-tool-integration), and the [Configuration System Reference](20-configuration-system-reference).