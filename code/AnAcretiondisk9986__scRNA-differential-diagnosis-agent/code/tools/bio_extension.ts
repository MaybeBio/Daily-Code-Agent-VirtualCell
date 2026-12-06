/**
 * bio_extension.ts
 * Native Pi Agent Extension registering 4 strictly blinded local bioinformatics tools:
 *   - search_db            : CellMarker 2.0 (Normal) + PanglaoDB hypergeometric enrichment with K & PMID counts
 *   - query_expr           : Active positive/negative marker expression verification against cluster_expr SQLite
 *   - top_genes            : Top specificity-ranked (pct_in - pct_out) or expression-ranked genes
 *   - screen_lineage_panel : Tissue-adaptive database-mined pan-lineage conflict & artifact screen
 *
 * Run with `--no-builtin-tools -ne -e ./tools/bio_extension.ts` for 100% airtight blinding
 * (the model physically cannot read benchmark_answer_key.csv or run arbitrary shell commands).
 */
import { execFileSync } from "node:child_process";
import * as path from "node:path";
import { fileURLToPath } from "node:url";
import type { ExtensionAPI } from "@earendil-works/pi-coding-agent";
import { Type } from "typebox";

const THIS_DIR = path.dirname(fileURLToPath(import.meta.url));
const BIO_TOOLS_PY = process.env.BIO_TOOLS_PY || path.resolve(THIS_DIR, "bio_tools.py");
const PYTHON_BIN = process.env.PYTHON || (process.platform === "win32" ? "python" : "python3");

function runBioTool(args: string[]): string {
	return execFileSync(PYTHON_BIN, [BIO_TOOLS_PY, ...args], {
		encoding: "utf-8",
		maxBuffer: 4 * 1024 * 1024,
	});
}

export default function (pi: ExtensionAPI) {
	pi.registerTool({
		name: "search_db",
		label: "Search Marker DB",
		description:
			"Search cleaned CellMarker 2.0 (Normal cells) and PanglaoDB via hypergeometric enrichment. Returns set size K, PMID count, -log10(p), and GIANT_SET_BIAS_RISK warnings when K > 500.",
		parameters: Type.Object({
			genes: Type.Array(Type.String(), { description: "Uppercase gene symbols to query." }),
			tissue: Type.Optional(
				Type.String({ description: "Tissue filter, e.g. 'Blood' (default) or 'all'." }),
			),
			top_k: Type.Optional(Type.Integer({ description: "Max hits per database (default 6)." })),
		}),
		async execute(_toolCallId, params) {
			const geneArg = params.genes.join(",");
			const tissue = params.tissue || "Blood";
			const topK = String(params.top_k ?? 6);
			const out = runBioTool(["search-db", "--genes", geneArg, "--tissue", tissue, "--top", topK]);
			return { content: [{ type: "text", text: out }], details: {} };
		},
	});

	pi.registerTool({
		name: "query_expr",
		label: "Query Cluster Expression",
		description:
			"Actively query exact expression (avg_log_exp, bg_log_exp, pct_in, pct_out, diff_pct, call) of ANY positive or negative/excluding discriminating genes in a cluster case_id.",
		parameters: Type.Object({
			case_id: Type.String({ description: "The cluster case_id, e.g. 'clean_C4'." }),
			genes: Type.Array(Type.String(), {
				description: "Gene symbols to verify (both positive hallmarks and negative excluding markers).",
			}),
		}),
		async execute(_toolCallId, params) {
			const out = runBioTool(["query-expr", "--case-id", params.case_id, "--genes", params.genes.join(",")]);
			return { content: [{ type: "text", text: out }], details: {} };
		},
	});

	pi.registerTool({
		name: "top_genes",
		label: "Top Specificity Genes",
		description:
			"Inspect top genes for a cluster ranked by specificity (pct_in - pct_out) or mean log expression, avoiding avg_log2FC inflation on rare clusters.",
		parameters: Type.Object({
			case_id: Type.String({ description: "The cluster case_id." }),
			by: Type.Optional(
				Type.Union([Type.Literal("specificity"), Type.Literal("expression")], {
					description: "Ranking criterion (default: specificity).",
				}),
			),
			limit: Type.Optional(Type.Integer({ description: "Number of genes to return (default 15)." })),
		}),
		async execute(_toolCallId, params) {
			const by = params.by || "specificity";
			const limit = String(params.limit ?? 15);
			const out = runBioTool(["top-genes", "--case-id", params.case_id, "--by", by, "--limit", limit]);
			return { content: [{ type: "text", text: out }], details: {} };
		},
	});

	pi.registerTool({
		name: "screen_lineage_panel",
		label: "Screen Pan-Lineage Conflicts",
		description:
			"Run a tissue-adaptive pan-lineage conflict & artifact screen (auto-mined from CellMarker 2.0 + PanglaoDB across Blood, Pancreas, Liver, Lung, Kidney) to detect heterotypic doublets or non-specific/MT-stress artifacts.",
		parameters: Type.Object({
			case_id: Type.String({ description: "The cluster case_id to screen." }),
			tissue: Type.Optional(
				Type.String({ description: "Tissue name (default 'auto', inferred from case metadata: Blood, Pancreas, Liver, Lung, Kidney)." }),
			),
		}),
		async execute(_toolCallId, params) {
			const tissue = params.tissue || "auto";
			const out = runBioTool(["screen-lineage", "--case-id", params.case_id, "--tissue", tissue]);
			return { content: [{ type: "text", text: out }], details: {} };
		},
	});
}
