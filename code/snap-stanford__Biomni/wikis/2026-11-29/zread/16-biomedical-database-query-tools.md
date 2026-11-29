

This page dissects the `biomni/tool/database.py` module — a ~5,000-line library of `query_*` functions that give the Biomni agent programmatic access to over thirty public biomedical APIs, from UniProt and ClinVar to OpenFDA and ChEMBL. Rather than hard-coding one wrapper per database, the module implements a single, repeating architectural contract: **schema-guided natural-language-to-URL translation**, executed by a shared REST client, with results condensed before they re-enter the agent's context window. We examine that pipeline, its specialized execution paths (NCBI E-utilities, GraphQL, BLAST, OpenFDA parameter composition), and how the tools are surfaced to the agent through the registry.

Sources: [database.py](biomni/tool/database.py#L1-L14), [database.py (descriptions)](biomni/tool/tool_description/database.py#L1-L732)

## Architectural Hypothesis: One Pipeline, Many Databases

Every public tool in the module follows the same four-stage pipeline. The agent (or a human script) passes either a natural-language `prompt` or a direct `endpoint`; the pipeline resolves that into a concrete URL, executes it, and returns a predictable dictionary envelope. This uniformity is what makes the module scalable — adding a database means writing one function that loads a pickled API schema and delegates to shared helpers.

```mermaid
flowchart TD
    A["Caller: agent LLM or Python script<br/>query_uniprot / query_openfda / ..."] --> B{Invocation mode}
    B -->|"prompt (natural language)"| C["Load pickled API schema<br/>schema_db/&lt;db&gt;.pkl"]
    C --> D["_query_llm_for_api<br/>temperature = 0.0, JSON-only system template"]
    D --> E{"JSON parse OK?"}
    E -->|"no"| F["Return success=False<br/>+ raw_response for debugging"]
    E -->|"yes"| G["Extract full_url + description"]
    B -->|"endpoint (direct)"| H["Normalize: prepend base URL<br/>if path/relative"]
    G --> I["_query_rest_api<br/>GET/POST, uniform error envelope"]
    H --> I
    I --> J{verbose?}
    J -->|"False"| K["_format_query_results<br/>sample lists, truncate strings"]
    J -->|"True"| L["Full API payload"]
    K --> M["Result dict:<br/>success / result / query_info / error"]
    L --> M
```

The module sits at the center of a small dependency web: it pulls LLM access from `biomni.llm`, global model/credentials from `biomni.config`, HPO parsing from `biomni.utils`, and static API schemas from the `schema_db` pickle directory; its public functions are then described in `tool_description/database.py` and ingested by the `ToolRegistry`.

```mermaid
flowchart LR
    subgraph database.py
        H1["get_hpo_names"]
        P["_query_llm_for_api"]
        R["_query_rest_api"]
        N["_query_ncbi_database"]
        Q["query_* public tools"]
    end
    C1["biomni.config<br/>default_config"] --> P
    L1["biomni.llm<br/>get_llm"] --> P
    U1["biomni.utils<br/>parse_hpo_obo"] --> H1
    S1[("schema_db/*.pkl<br/>33 API schemas")] --> P
    P --> Q
    R --> Q
    N --> Q
    TD["tool_description/database.py"] --> TR["ToolRegistry<br/>tool_registry.py"]
    Q -.registered as.- TD
    TR --> RET["model/retriever.py<br/>tool selection"]
```

Sources: [database.py](biomni/tool/database.py#L36-L108), [database.py](biomni/tool/database.py#L111-L196), [tool_registry.py](biomni/tool/tool_registry.py#L15-L34)

## The Shared Helper Layer

Four private helpers carry most of the architectural weight, and every public tool composes them in slightly different ways.

**`_query_llm_for_api`** is the translation engine. It reads the model name and API key from `default_config` (falling back to `claude-3-5-haiku-20241022` if config is unavailable), instantiates the LLM at **temperature 0.0** for deterministic translation, and composes a two-message exchange: a `SystemMessage` containing the database's API schema injected into a domain-expert template, and a `HumanMessage` carrying the user's query. Because LLMs sometimes add prose around JSON, the helper defensively locates the first `{` and last `}` before parsing; on any failure it returns a structured `success: False` dict with the raw response preserved for debugging.

Sources: [database.py](biomni/tool/database.py#L36-L108)

**`_query_rest_api`** is the single HTTP entry point for nearly all tools. It defaults to an `Accept: application/json` header, supports GET and POST, and normalizes outcomes into two envelopes: a success shape (`success`, `query_info` with endpoint/method/description, `result`) and an error shape that attempts to extract human-readable messages from common API error JSON fields (`messages`, `message`, `error`, `detail`) before falling back to raw response text. Every tool's error output therefore looks identical, which matters when the agent must reason about failures.

Sources: [database.py](biomni/tool/database.py#L111-L196)

**`_query_ncbi_database`** implements the two-step NCBI E-utilities dance used by the ClinVar, GEO, and dbSNP tools: an `esearch.fcgi` call with `retmax=100` and `usehistory=y`, followed by `esummary.fcgi` leveraging the returned `WebEnv`/`query_key` server-side session (with a fallback to direct ID-list fetching), then optional per-database result formatting. The returned dict pairs the interpreted `query_interpretation` with `total_results` and `formatted_results`, so callers can see both what was searched and what came back.

Sources: [database.py](biomni/tool/database.py#L199-L314)

**`_format_query_results`** is the context-window guardian. When `verbose=False` (the default for most tools), it recursively condenses API responses: lists are sampled down to three items plus a `_summary` metadata header, strings are truncated to 100 characters, and noisy keys (`raw_response`, `debug_info`, `request_details`) are excluded — with all thresholds configurable per call.

Sources: [database.py](biomni/tool/database.py#L317-L445)

> [!TIP]
> Every tool reads its query-language knowledge from a **pickled API schema** in `biomni/tool/schema_db/` (33 files, one per database, e.g. `uniprot.pkl`, `openfda.pkl`, `encode.pkl`). Prompt quality is therefore a data problem, not a code problem: to improve how the agent queries a database, refine the corresponding pickle's schema content, not the function code.

## Anatomy of a Canonical Tool: `query_uniprot`

Reading `query_uniprot` end-to-end reveals the template every other tool instantiates:

| Stage | Lines | Behavior |
|---|---|---|
| Guard | L476–L477 | Reject calls with neither `prompt` nor `endpoint` |
| Schema load | L482–L484 | `pickle.load` of `schema_db/uniprot.pkl` |
| LLM translation | L487–L518 | Domain-expert system template ("protein biology expert… search reviewed Swiss-Prot first, assume human taxonomy 9606, use `gene_exact:`…") → JSON with `full_url` + `description` |
| Endpoint normalization | L530–L536 | Direct endpoints get the `https://rest.uniprot.org` base URL prepended if relative |
| Execution | L538–L541 | Delegation to `_query_rest_api` |

Sources: [database.py](biomni/tool/database.py#L448-L541)

Two invocation modes exist across the whole module, and choosing between them is the main integration decision for intermediate developers:

| Dimension | `prompt` mode | `endpoint` mode |
|---|---|---|
| Input | Natural language | Path or full URL |
| LLM dependency | Yes (one call, temp 0.0) | None |
| Determinism | Depends on model + schema | Fully deterministic |
| Cost/latency | +1 LLM round-trip | HTTP only |
| Best for | Exploratory agent queries | Scripts, pipelines, reproducibility |

Note that the LLM's job is deliberately narrow: it never touches your data — it only emits a URL and a description. The actual data fetch is plain HTTP via `requests`.

Sources: [database.py](biomni/tool/database.py#L471-L541)

## The Database Catalog

The registered tool surface — defined in `tool_description/database.py` and spanning 33 schema-backed databases — groups naturally by biological domain:

| Domain | Tools | Primary APIs |
|---|---|---|
| Protein & structure | `query_uniprot`, `query_alphafold`, `query_interpro`, `query_pdb`, `query_pdb_identifiers`, `query_emdb`, `blast_sequence` | UniProt REST, AlphaFold DB, InterPro, RCSB PDB/Data API, EMDB, NCBI BLAST |
| Pathways & interactions | `query_kegg`, `query_reactome`, `query_stringdb`, `query_opentarget` | KEGG REST, Reactome, STRING, OpenTargets (GraphQL) |
| Genomics, variants & regulation | `query_clinvar`, `query_dbsnp`, `query_geo`, `query_gnomad`, `query_gwas_catalog`, `query_ensembl`, `query_ucsc`, `query_regulomedb`, `query_remap`, `query_jaspar`, `query_monarch` | NCBI E-utilities, gnomAD, GWAS Catalog, Ensembl/UCSC REST, RegulomeDB, ReMap, JASPAR, Monarch |
| Pharmacology & chemistry | `query_openfda`, `query_gtopdb`, `query_pubchem`, `query_chembl`, `query_unichem` | openFDA, Guide to PHARMACOLOGY, PubChem PUG-REST, ChEMBL, UniChem |
| Omics data repositories | `query_pride`, `query_encode`, `query_synapse`, `query_cbioportal` | PRIDE, ENCODE Portal, Synapse REST, cBioPortal |
| Organisms & ecology | `query_worms`, `query_iucn`, `query_paleobiology`, `query_mpd` | WoRMS, IUCN Red List, PBDB, Mouse Phenome Database |

Sources: [database.py (descriptions)](biomni/tool/tool_description/database.py#L3-L599), [schema_db/](biomni/tool/schema_db)

Each description entry is a schema-conformant dictionary (`name`, `description`, `required_parameters`, `optional_parameters` with types and defaults) — exactly the contract `ToolRegistry.validate_tool` enforces (required keys: `name`, `description`, `required_parameters`). The registry assigns sequential integer IDs and builds a `(docid, document_content)` DataFrame, which is what the retrieval layer searches over when the agent decides which tool to invoke.

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L15-L34), [tool_description/database.py](biomni/tool/tool_description/database.py#L1-L107)

## Specialized Execution Paths

Beyond the canonical template, four tool families deviate in instructive ways.

**NCBI E-utilities family.** `query_clinvar`, `query_geo` (GDS/GEOPROFILES), and `query_dbsnp` share `_query_ncbi_database`, exposing an extra `search_term` parameter that bypasses LLM translation entirely and hits the search API directly — a useful escape hatch when you already know NCBI query syntax.

Sources: [database.py](biomni/tool/database.py#L199-L314), [tool_description/database.py](biomni/tool/tool_description/database.py#L222-L268)

**OpenFDA parameter composition.** `query_openfda` accepts structured `search_params`, `count_params`, `sort_params`, and `skip_results` that are composed into openFDA's query-string syntax. The offline test suite pins this contract precisely: a dict of field→value pairs becomes `field:"value"` terms joined by `AND`, list values expand to `("a" OR "b")`, sorting serializes as `field:desc`, and a default `limit=100` is applied — while a caller-provided full URL with its own query string is passed through untouched.

| Parameter | Serialized form | Example |
|---|---|---|
| `search_params={"patient.drug.medicinalproduct": "lipitor"}` | `patient.drug.medicinalproduct:"lipitor"` | drug event search |
| `search_params={field: ["lipitor","aspirin"], "serious": "1"}` | `field:("lipitor" OR "aspirin") AND serious:"1"` | multi-value + filter |
| `count_params` | `count=patient.reaction.reactionmeddrapt.exact` | reaction frequency counts |
| `sort_params={"receivedate":"desc"}, skip_results=1` | `sort=receivedate:desc&skip=1` | pagination |

Sources: [tests/test_openfda_direct_parameters.py](tests/test_openfda_direct_parameters.py#L30-L48), [tool_description/database.py](biomni/tool/tool_description/database.py#L336-L355)

**ENCODE resilience.** `query_encode` shows the most defensive tool: it force-appends `format=json` to search endpoints, injects a `limit` parameter when absent, attaches `data_location_info` (data type, search strategy, endpoint used) to successful results for agent interpretability, and on a 404 error falls back to a hard-coded simplified ChIP-seq query for transcription-factor prompts.

Sources: [database.py](biomni/tool/database.py#L4850-L4993)

**BLAST.** `blast_sequence` is the only tool in the module with no `prompt` parameter — it wraps BioPython's `NCBIWWW` against `core_nt`/`nr` databases with `blastn`/`blastp` programs, importing `Bio.Blast` at module top level alongside the REST machinery.

Sources: [database.py](biomni/tool/database.py#L8-L9), [tool_description/database.py](biomni/tool/tool_description/database.py#L383-L392)

## Result Contract and Failure Semantics

Every tool returns a dictionary whose shape callers can rely on across all 30+ databases:

| Outcome | Keys returned |
|---|---|
| Success (REST) | `success=True`, `query_info` (endpoint/method/description), `result` (parsed JSON or `raw_text` fallback) |
| Success (NCBI) | `database`, `query_interpretation`, `total_results`, `formatted_results` |
| LLM translation failure | `success=False`, `error`, `raw_response` (LLM output preserved for diagnosis) |
| HTTP failure | `success=False`, `error` (message extracted from API error JSON), `query_info`, `response_url_error`, `response_text` |

This uniformity is load-bearing: the agent's ReAct loop inspects these dicts to decide whether to retry, refine a query, or try another tool. The `_format_query_results` condensation (applied when `verbose=False`) keeps successful payloads small enough for the LLM context — at the cost of completeness.

Sources: [database.py](biomni/tool/database.py#L157-L196), [database.py](biomni/tool/database.py#L302-L314)

> [!TIP]
> The **non-verbose default is lossy by design** — lists collapse to 3 samples with `_summary` metadata and strings truncate at 100 characters. When a downstream step needs exact full records (e.g., accession numbers for follow-up queries), pass `verbose=True` explicitly rather than assuming the sample represents the complete payload.

## Next Steps

The database tools are one layer of a larger tool system. To understand how these functions get discovered and selected at agent runtime, continue with [Tool Registry and Descriptions](13-tool-registry-and-descriptions) and [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection). For the full survey of the other domain modules that share this architecture (genomics, pharmacology, immunology, etc.), see [Domain Tool Library Tour](15-domain-tool-library-tour). To wire external MCP servers alongside these built-in tools, proceed to [MCP External Tool Integration](17-mcp-external-tool-integration), and for guidelines on adding your own database wrapper, consult [Contributing New Tools](24-contributing-new-tools).