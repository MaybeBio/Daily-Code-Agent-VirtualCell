# /create selection record — organ-chip-sim (CONA-231 "From Vision to Environment")

SELECTED: Hardened transport environment — make the five-verb env (configure/reset/step/observe/score) actually COMPUTE a transport outcome over the chipsim-transport surrogate (RDKit + Boltz-2 feature arms), held honest by a frozen real-data anchor (TDC Caco2_Wang + Pgp).
          class: refine    score: 108.0 (raw 90.0 ×1.2)
BY:       agent · assumed  (CTO; the principal can reject the reframing and scope below)
FOCUS:    default — highest-feasibility first environment for the "From Vision to Environment" initiative

HUMAN:
- 2026-12-22 — Vision stated by matthew-mo (CONA-231): an in-silico, biologically-inspired "lab-on-a-chip" environment generator; a drug-transport model from synthetic data + biological simulation models; "start with available data as reference, but derive methodology to build the environment WITHOUT data constraints, to be a fully autonomously improve method" riding on BLMs (text reasoning e.g. Bioreason; 3D/affinity e.g. Boltz); packaging vision = an end-to-end sandbox developer interface with async self-improvement; constraints = solo project, free-tier molab (32 GB GPU), avoid high bills, Vertex only if timeline requires, no urgency.

ASSUMED (CTO — principal may reject):
- The "WITHOUT data constraints / fully autonomous self-improvement" framing is reframed to "MINIMAL labeled anchor + synthetic generation." Rationale is a feasibility fact, not a preference: fully-synthetic retraining with no external anchor collapses (Shumailov et al., Nature s41586-024-07566-y; Seddik proof) — blm-env-construction-feasibility.md f1,2,8. A small frozen, never-trained-on real-data set is required to keep any self-improving loop honest.
- "From scratch" most feasibly means ASSEMBLE existing open engines (Vivarium compose, Boltz-2 affinity, PhysiCell/SBML dynamics), not invent a new simulator — landscape-env-generators.md f8,9.
- Build the FIRST concrete runnable environment before the generator or the self-improve loop; those are deferred to spike-gated follow-on tickets (approvals row 211: one workstream per ticket).
- "GXL dataset search" is read as Google Dataset Search (GXL alone is a graph file format) — dataset-feasibility.md f7. Confirmable at /define.
- The molab-first GPU envelope, Vertex only on a recorded insufficiency finding under the $300 cap, and "a null finding is a publishable outcome" carry forward from chipsim-transport-poc.

WHY (the findings that drove reach/impact):
- There is a real, open seam to extend: the five-verb Environment contract already exists in projects/lung-on-chipsim/chipsim/sandbox/env.py but ships 0.1.0-prewired and refuses to emit numbers (internal-seams.md f5); the surrogate, @stage trace+checkpoint, feature-arm protocol and frozen eval harness are all in place (internal-seams.md f1,3,4).
- The compute path is already proven on the free tier: one Boltz-2 ABCB1 co-fold peaked 29.9 GiB / ~230 s on the 32 GB molab runner (chipsim-transport-poc/ledger.md exp1).
- An open, citable honest anchor exists today: frozen TDC Caco2_Wang (906, CC BY 4.0) + Pgp (1212) (dataset-feasibility.md f2,3,6).
- It directly answers the success criterion ("a feed-forward system to create/generate an in-silico environment of a biologically-inspired constructed physical system") with a first runnable environment, and fixes the lung null-result's core lesson — "nothing was run" (internal-seams.md f8).

PRICED:   none (winner cleared the bar with no spike required).

SPIKES (deferred creations — follow-on tickets, each its own workstream per row 211):
- Feed-forward generator (NL/target spec -> runnable mechanistic env; LLM + Boltz-2 + Vivarium/PhysiCell) — create, weighted 76.7, route: spike (confidence 2 < floor 4). Riskiest claim to falsify: an LLM can select mechanisms/parameters that compose into a runnable env matching a held-out reference better than a fixed baseline.
- Async self-improvement loop (generator+surrogate loop over Boltz-2 interaction data, frozen drift anchor) — create, weighted 66.7, route: spike. Riskiest claim: the loop improves a held-out real-data metric across rounds WITHOUT collapse, with a learned (not physics) oracle.

RUNNERS-UP:
- Sandbox developer interface (marimo) over the environment (refine, 80.0) — premature without a computing environment underneath; natural next refinement once the environment emits numbers.
- Infra: wire Modal middle rung + unblock molab credential 410 (refine, 72.0) — plumbing, low fit; folds into the build or a DevOps follow-up.

FOUND BY: experiment (learning) — the selection extends the chipsim-transport-poc experiment surfaces; its own evaluation is a held-out real-data metric (Found by: experiment/learning), so the ml lens applies.

## Routing note (CTO)
The rubric classes the winner as a refinement (refine -> /design). It is nonetheless routed through **/define (experiment-mode PVR) first**, for two recorded reasons: (1) organ-chip-sim is a net-new workstream with NO existing PVR/A&D to amend — there is nothing for /design to extend yet; (2) the initiative's stated vision is materially reframed by feasibility (minimal anchor vs "without data constraints"), which the board should gate once, as it has gated every prior turn of this programme. /define's PVR-approval card is that single human gate.
