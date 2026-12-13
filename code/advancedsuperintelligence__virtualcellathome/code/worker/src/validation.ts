/**
 * VirtualCellAtHome — Strict Canonical Drug, HGNC Gene & CellGemma Context Validation
 * Prevents 100% of drug typos, missing SMILES, and bogus gene symbols before wasting volunteer GPU compute.
 * License: 0BSD (@advancedsuperintelligence)
 */

export const GENE_SYMBOL_RE = /^[A-Za-z0-9][A-Za-z0-9._-]{0,31}$/;
const INFO_CACHE_TTL_SECONDS = 30 * 24 * 60 * 60; // 30 days

export interface CuratedDrug {
  name: string;
  aliases?: string[];
  cid: number;
  molecular_formula: string;
  molecular_weight: string;
  canonical_smiles: string;
  drug_class: string;
  description: string;
}

/**
 * Verified FDA-approved / clinical small-molecule catalog with locked Canonical SMILES.
 * Includes every compound from manifests/priority_queue_v1.json plus high-priority oncology/repurposing drugs.
 */
export const CURATED_FDA_DRUGS: readonly CuratedDrug[] = [
  {
    name: "Furosemide",
    aliases: ["lasix"],
    cid: 3440,
    molecular_formula: "C12H11ClN2O5S",
    molecular_weight: "330.74",
    canonical_smiles: "NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl",
    drug_class: "Loop diuretic / NKCC1-NKCC2 inhibitor (FDA-approved, off-patent)",
    description:
      "Furosemide is a sulfonamide loop diuretic inhibiting Na+-K+-2Cl- cotransporters (SLC12A1/SLC12A2); included in the pre-registered ADULT_PDAC 3-drug loop-diuretic panel.",
  },
  {
    name: "Piretanide",
    aliases: ["arelix"],
    cid: 4849,
    molecular_formula: "C17H18N2O5S",
    molecular_weight: "362.4",
    canonical_smiles: "NS(=O)(=O)c1cc(C(=O)O)cc(N2CCCC2)c1Oc1ccccc1",
    drug_class: "Loop diuretic / NKCC1-NKCC2 inhibitor (off-patent)",
    description:
      "Piretanide is a phenoxybenzoic acid sulfonamide loop diuretic structurally related to furosemide and bumetanide; included in the pre-registered ADULT_PDAC 3-drug panel.",
  },
  {
    name: "Bumetanide",
    aliases: ["bumex"],
    cid: 2471,
    molecular_formula: "C17H20N2O5S",
    molecular_weight: "364.4",
    canonical_smiles: "CCCCNc1cc(C(=O)O)cc(S(N)(=O)=O)c1Oc1ccccc1",
    drug_class: "Loop diuretic / NKCC1-NKCC2 inhibitor (FDA-approved, off-patent)",
    description:
      "Bumetanide is a potent sulfonamide loop diuretic inhibiting NKCC1/NKCC2; serves as the negative-scoring structural comparator in the pre-registered ADULT_PDAC 3-drug panel.",
  },
  {
    name: "DMSO",
    aliases: ["dimethyl sulfoxide", "dmso_tf", "vehicle"],
    cid: 679,
    molecular_formula: "C2H6OS",
    molecular_weight: "78.14",
    canonical_smiles: "CS(C)=O",
    drug_class: "Vehicle control solvent",
    description:
      "Dimethyl sulfoxide (DMSO) 0.0 uM matched vehicle control used to anchor control-subtracted model predictions per cell line.",
  },
  {
    name: "Panobinostat",
    aliases: ["lbh589", "farydak"],
    cid: 6918837,
    molecular_formula: "C21H23N3O2",
    molecular_weight: "349.4",
    canonical_smiles: "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    drug_class: "Pan-HDAC inhibitor (FDA-approved)",
    description:
      "Panobinostat is an orally bioavailable pan-histone deacetylase (HDAC) inhibitor that blocks Class I, II, and IV HDAC enzymes, increasing histone acetylation, activating cell-cycle brakes (e.g., CDKN1A/p21), and suppressing oncogenic MYC/proliferation programs.",
  },
  {
    name: "Trametinib",
    aliases: ["gsk1120212", "mekinist"],
    cid: 11707110,
    molecular_formula: "C26H23FIN5O4",
    molecular_weight: "615.4",
    canonical_smiles: "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1",
    drug_class: "MEK1/MEK2 kinase inhibitor (FDA-approved)",
    description:
      "Trametinib is a selective, reversible allosteric inhibitor of MEK1 and MEK2 kinases in the RAS/RAF/MEK/ERK (MAPK) signaling cascade, strongly suppressing DUSP6, ETV4/5, and downstream proliferative signaling.",
  },
  {
    name: "Metformin",
    aliases: ["glucophage"],
    cid: 4091,
    molecular_formula: "C4H11N5",
    molecular_weight: "129.16",
    canonical_smiles: "CN(C)C(=N)NC(=N)N",
    drug_class: "AMPK activator / biguanide (FDA-approved, off-patent)",
    description:
      "Metformin is a first-line biguanide metabolic modulator that inhibits mitochondrial complex I, activates AMPK energy-sensing pathways, and suppresses hepatic gluconeogenesis and anabolic growth.",
  },
  {
    name: "Sirolimus",
    aliases: ["rapamycin", "rapamune"],
    cid: 5284616,
    molecular_formula: "C51H79NO13",
    molecular_weight: "914.2",
    canonical_smiles:
      "CO[C@H]1C[C@@H]2CC[C@@H](C)[C@@](O)(O2)C(=O)C(=O)N2CCCC[C@H]2C(=O)O[C@H]([C@H](C)C[C@@H]2CC[C@@H](O)[C@H](OC)C2)CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C/C=C/C=C/1C",
    drug_class: "mTORC1 inhibitor (FDA-approved, off-patent)",
    description:
      "Sirolimus (rapamycin) is a macrolide allosteric inhibitor of mTORC1 that dampens cap-dependent translation, induces autophagy, and modulates cellular senescence and immune signaling.",
  },
  {
    name: "Disulfiram",
    aliases: ["antabuse"],
    cid: 3117,
    molecular_formula: "C10H20N2S4",
    molecular_weight: "296.5",
    canonical_smiles: "CCN(CC)C(=S)SSC(=S)N(CC)CC",
    drug_class: "ALDH / NPL4-p97 inhibitor (FDA-approved, off-patent)",
    description:
      "Disulfiram is an FDA-approved aldehyde dehydrogenase inhibitor whose copper-complexed metabolite blocks NPL4/p97 protein-turnover pathways in tumor cells.",
  },
  {
    name: "Niclosamide",
    aliases: ["niclocide"],
    cid: 4477,
    molecular_formula: "C13H8Cl2N2O4",
    molecular_weight: "327.12",
    canonical_smiles: "O=C(Nc1ccc([N+](=O)[O-])cc1Cl)c1cc(Cl)ccc1O",
    drug_class: "STAT3 / Wnt / mitochondrial uncoupler (FDA-approved, off-patent)",
    description:
      "Niclosamide is an oral salicylanilide anthelmintic that uncouples mitochondrial oxidative phosphorylation and inhibits STAT3, Wnt/beta-catenin, and mTORC1 signaling.",
  },
  {
    name: "Vorinostat",
    aliases: ["saha", "zolinza"],
    cid: 5311,
    molecular_formula: "C14H20N2O3",
    molecular_weight: "264.32",
    canonical_smiles: "O=C(CCCCCCC(=O)Nc1ccccc1)NO",
    drug_class: "Class I/II HDAC inhibitor (FDA-approved)",
    description:
      "Vorinostat (SAHA) is a hydroxamic acid histone deacetylase (HDAC) inhibitor approved for cutaneous T-cell lymphoma that promotes chromatin opening, cell-cycle arrest, and apoptosis.",
  },
  {
    name: "Venetoclax",
    aliases: ["abt-199", "abt199", "venclexta"],
    cid: 49846579,
    molecular_formula: "C45H50ClN7O7S",
    molecular_weight: "868.4",
    canonical_smiles:
      "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1",
    drug_class: "BCL-2 selective inhibitor (FDA-approved)",
    description:
      "Venetoclax is a highly selective BH3-mimetic inhibitor of the anti-apoptotic protein BCL-2, restoring mitochondrial programmed cell death (apoptosis) in hematologic and solid malignancies.",
  },
  {
    name: "Osimertinib",
    aliases: ["azd9291", "tagrisso"],
    cid: 71496458,
    molecular_formula: "C28H33N7O2",
    molecular_weight: "499.6",
    canonical_smiles: "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    drug_class: "3rd-gen EGFR T790M inhibitor (FDA-approved)",
    description:
      "Osimertinib is a third-generation irreversible EGFR tyrosine kinase inhibitor targeting both EGFR-sensitizing and T790M resistance mutations.",
  },
  {
    name: "Ruxolitinib",
    aliases: ["incb018424", "jakafi"],
    cid: 25126798,
    molecular_formula: "C17H18N6",
    molecular_weight: "306.37",
    canonical_smiles: "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1",
    drug_class: "JAK1/JAK2 inhibitor (FDA-approved)",
    description:
      "Ruxolitinib is a selective Janus kinase (JAK1/JAK2) inhibitor that dampens STAT-mediated cytokine and interferon transcriptional signaling.",
  },
  {
    name: "Celecoxib",
    aliases: ["celebrex"],
    cid: 2662,
    molecular_formula: "C17H14F3N3O2S",
    molecular_weight: "381.4",
    canonical_smiles: "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
    drug_class: "COX-2 selective inhibitor (FDA-approved, off-patent)",
    description:
      "Celecoxib is a selective cyclooxygenase-2 (COX-2) nonsteroidal anti-inflammatory drug that suppresses prostaglandin E2 synthesis and inflammatory signaling.",
  },
  {
    name: "Atorvastatin",
    aliases: ["lipitor"],
    cid: 60823,
    molecular_formula: "C33H35FN2O5",
    molecular_weight: "558.6",
    canonical_smiles: "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
    drug_class: "HMG-CoA reductase / mevalonate inhibitor (FDA-approved, off-patent)",
    description:
      "Atorvastatin is a competitive HMG-CoA reductase inhibitor that blocks the mevalonate pathway, lowering cholesterol biosynthesis and protein prenylation.",
  },
  {
    name: "Valproic Acid",
    aliases: ["valproate", "depakote", "depakene"],
    cid: 3121,
    molecular_formula: "C8H16O2",
    molecular_weight: "144.21",
    canonical_smiles: "CCCC(CCC)C(=O)O",
    drug_class: "Class I HDAC inhibitor (FDA-approved, off-patent)",
    description:
      "Valproic acid is a short-chain branched fatty acid anticonvulsant that acts as a Class I histone deacetylase (HDAC) inhibitor.",
  },
  {
    name: "Sotorasib",
    aliases: ["amg 510", "amg510", "lumakras"],
    cid: 137278711,
    molecular_formula: "C30H30F2N6O3",
    molecular_weight: "560.6",
    canonical_smiles: "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)[C@@H](C)C1",
    drug_class: "KRAS G12C covalent inhibitor (FDA-approved)",
    description:
      "Sotorasib (AMG 510) is a first-in-class covalent small-molecule inhibitor that locks mutant KRAS G12C in its inactive GDP-bound state, shutting down downstream MAPK/ERK signaling.",
  },
  {
    name: "Bortezomib",
    aliases: ["velcade", "ps-341"],
    cid: 387447,
    molecular_formula: "C19H25BN4O4",
    molecular_weight: "384.2",
    canonical_smiles: "CC(C)CC(NC(=O)C(Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
    drug_class: "26S proteasome inhibitor (FDA-approved)",
    description:
      "Bortezomib is a reversible 26S proteasome inhibitor that induces unfolded protein / ER stress (UPR), blocks NF-kB activation, and triggers apoptosis in rapidly dividing plasma and tumor cells.",
  },
  {
    name: "Olaparib",
    aliases: ["azd2281", "lynparza"],
    cid: 23725625,
    molecular_formula: "C24H23FN4O3",
    molecular_weight: "434.5",
    canonical_smiles: "O=C(c1cc(Cc2n[nH]c(=O)c3ccccc23)ccc1F)N1CCN(C(=O)C2CC2)CC1",
    drug_class: "PARP1/2 inhibitor (FDA-approved)",
    description:
      "Olaparib is an oral poly(ADP-ribose) polymerase (PARP1/2) inhibitor that traps PARP on DNA single-strand breaks, creating synthetic lethality in BRCA1/2-deficient homologous recombination cells.",
  },
  {
    name: "Imatinib",
    aliases: ["gleevec", "sti571"],
    cid: 5291,
    molecular_formula: "C29H31N7O",
    molecular_weight: "493.6",
    canonical_smiles: "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    drug_class: "BCR-ABL / KIT / PDGFR tyrosine kinase inhibitor (FDA-approved)",
    description:
      "Imatinib is a targeted tyrosine kinase inhibitor of BCR-ABL, c-KIT, and PDGFR used in chronic myeloid leukemia and gastrointestinal stromal tumors.",
  },
  {
    name: "Erlotinib",
    aliases: ["tarceva"],
    cid: 176870,
    molecular_formula: "C22H23N3O4",
    molecular_weight: "393.4",
    canonical_smiles: "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
    drug_class: "1st-gen EGFR tyrosine kinase inhibitor (FDA-approved)",
    description:
      "Erlotinib is a reversible ATP-competitive inhibitor of the epidermal growth factor receptor (EGFR) tyrosine kinase.",
  },
  {
    name: "Gefitinib",
    aliases: ["iressa"],
    cid: 123631,
    molecular_formula: "C22H24ClFN4O3",
    molecular_weight: "446.9",
    canonical_smiles: "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    drug_class: "1st-gen EGFR tyrosine kinase inhibitor (FDA-approved)",
    description:
      "Gefitinib is a selective EGFR tyrosine kinase inhibitor that blocks EGFR autophosphorylation and downstream MAPK/PI3K survival signaling.",
  },
  {
    name: "Tamoxifen",
    aliases: ["nolvadex"],
    cid: 2733526,
    molecular_formula: "C26H29NO",
    molecular_weight: "371.5",
    canonical_smiles: "CCC(=C(c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
    drug_class: "Selective estrogen receptor modulator (FDA-approved, off-patent)",
    description:
      "Tamoxifen is a selective estrogen receptor modulator (SERM) that competitively blocks estrogen receptor transcriptional programs in breast tissue.",
  },
  {
    name: "Aspirin",
    aliases: ["acetylsalicylic acid"],
    cid: 2244,
    molecular_formula: "C9H8O4",
    molecular_weight: "180.16",
    canonical_smiles: "CC(=O)Oc1ccccc1C(=O)O",
    drug_class: "COX-1/COX-2 inhibitor (FDA-approved, off-patent)",
    description:
      "Aspirin (acetylsalicylic acid) irreversibly acetylates cyclooxygenase enzymes (COX-1/COX-2), suppressing prostaglandin synthesis and NF-kB inflammatory cascades.",
  },
  {
    name: "Ibuprofen",
    aliases: ["advil", "motrin"],
    cid: 3672,
    molecular_formula: "C13H18O2",
    molecular_weight: "206.28",
    canonical_smiles: "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    drug_class: "Non-selective COX inhibitor (FDA-approved, off-patent)",
    description:
      "Ibuprofen is a propionic acid nonsteroidal anti-inflammatory drug that reversibly inhibits COX-1 and COX-2.",
  },
];

const CURATED_DRUG_INDEX = new Map<string, CuratedDrug>();
for (const d of CURATED_FDA_DRUGS) {
  CURATED_DRUG_INDEX.set(d.name.toLowerCase(), d);
  for (const a of d.aliases ?? []) {
    CURATED_DRUG_INDEX.set(a.toLowerCase(), d);
  }
}

export function lookupCuratedDrug(rawName: string): CuratedDrug | null {
  const key = rawName.trim().toLowerCase();
  if (!key) return null;
  return CURATED_DRUG_INDEX.get(key) ?? null;
}

export interface PubChemDrugInfo {
  verified: boolean;
  name: string;
  canonical_name: string;
  cid: number | null;
  description: string;
  description_source: string;
  molecular_formula: string;
  molecular_weight: string;
  canonical_smiles: string;
  pubchem_url: string;
  source: "curated" | "pubchem" | "fallback";
}

export type FetchLike = (input: string | Request, init?: RequestInit) => Promise<Response>;

/**
 * Edge-cached NIH PubChem lookup for a compound name.
 * Returns verified=true only when a real chemical structure (preferring stereochemical IsomericSMILES) is confirmed.
 */
export async function fetchPubChemDrugInfo(
  rawName: string,
  cache: Cache | null,
  ctx?: ExecutionContext | null,
  fetchImpl: FetchLike = fetch
): Promise<PubChemDrugInfo> {
  const name = rawName.trim();
  const normKey = name.toLowerCase();
  const encoded = encodeURIComponent(name);
  const curated = lookupCuratedDrug(name);

  const cacheKey = new Request(
    `https://cache.virtualcellathome.internal/api/v3/info/drug/${encodeURIComponent(normKey)}`
  );
  if (cache) {
    try {
      const hit = await cache.match(cacheKey);
      if (hit) {
        return (await hit.json()) as PubChemDrugInfo;
      }
    } catch {
      // ignore cache read error
    }
  }

  let cid: number | null = curated?.cid ?? null;
  let canonicalName = curated?.name ?? name;
  let description = "";
  let descriptionSource = "";
  let molecularFormula = curated?.molecular_formula ?? "";
  let molecularWeight = curated?.molecular_weight ?? "";
  let canonicalSmiles = curated?.canonical_smiles ?? "";
  let pubchemMatched = false;

  try {
    const [descResp, propResp] = await Promise.all([
      fetchImpl(`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${encoded}/description/JSON`, {
        headers: { Accept: "application/json", "User-Agent": "VirtualCellAtHome/0.3 (@advancedsuperintelligence)" },
        signal: AbortSignal.timeout(4500),
      }),
      fetchImpl(
        `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${encoded}/property/Title,IsomericSMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight/JSON`,
        {
          headers: { Accept: "application/json", "User-Agent": "VirtualCellAtHome/0.3 (@advancedsuperintelligence)" },
          signal: AbortSignal.timeout(4500),
        }
      ),
    ]);

    if (descResp.ok) {
      const descJson = (await descResp.json()) as {
        InformationList?: {
          Information?: Array<{
            CID?: number;
            Title?: string;
            Description?: string;
            DescriptionSourceName?: string;
          }>;
        };
      };
      const infos = descJson.InformationList?.Information ?? [];
      for (const info of infos) {
        if (info.CID && !cid) cid = info.CID;
        if (info.Title && !curated && canonicalName === name) canonicalName = info.Title.trim();
        if (info.Description && info.Description.length > 40) {
          description = info.Description;
          descriptionSource = info.DescriptionSourceName || "NIH PubChem";
          if (/NCI|MeSH|ChEBI/i.test(descriptionSource)) break;
        }
      }
    }

    if (propResp.ok) {
      const propJson = (await propResp.json()) as {
        PropertyTable?: {
          Properties?: Array<{
            CID?: number;
            Title?: string;
            MolecularFormula?: string;
            MolecularWeight?: string | number;
            IsomericSMILES?: string;
            SMILES?: string;
            CanonicalSMILES?: string;
            ConnectivitySMILES?: string;
          }>;
        };
      };
      const prop = propJson.PropertyTable?.Properties?.[0];
      if (prop) {
        if (prop.CID) cid = prop.CID;
        if (prop.Title && !curated) canonicalName = prop.Title.trim();
        if (prop.MolecularFormula) molecularFormula = prop.MolecularFormula;
        if (prop.MolecularWeight != null) molecularWeight = String(prop.MolecularWeight);
        // Always prefer exact stereochemical IsomericSMILES (returned as IsomericSMILES or SMILES by PUG REST)
        // over connectivity-only CanonicalSMILES / ConnectivitySMILES.
        const smiles = prop.IsomericSMILES || prop.SMILES || prop.CanonicalSMILES || prop.ConnectivitySMILES || "";
        if (smiles) {
          canonicalSmiles = smiles;
          pubchemMatched = true;
        }
      }
    }
  } catch {
    // Fall back to curated catalog if available
  }

  const verified = Boolean(canonicalSmiles);
  const payload: PubChemDrugInfo = {
    verified,
    name: canonicalName,
    canonical_name: canonicalName,
    cid,
    description:
      description ||
      curated?.description ||
      (verified
        ? `Small-molecule compound indexed in NIH PubChem (${canonicalName}).`
        : `Unrecognized compound '${name}'. Check spelling or select from the verified FDA catalog.`),
    description_source: descriptionSource || (curated ? "curated-fda" : verified ? "NIH PubChem" : "unverified"),
    molecular_formula: molecularFormula,
    molecular_weight: molecularWeight,
    canonical_smiles: canonicalSmiles,
    pubchem_url: cid
      ? `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}`
      : `https://pubchem.ncbi.nlm.nih.gov/#query=${encoded}`,
    source: pubchemMatched ? "pubchem" : curated ? "curated" : "fallback",
  };

  if (cache && verified) {
    const resp = new Response(JSON.stringify(payload), {
      headers: {
        "Content-Type": "application/json; charset=utf-8",
        "Cache-Control": `public, max-age=${INFO_CACHE_TTL_SECONDS}`,
      },
    });
    if (ctx) ctx.waitUntil(cache.put(cacheKey, resp));
    else await cache.put(cacheKey, resp).catch(() => {});
  }

  return payload;
}

export interface DrugResolutionResult {
  ok: boolean;
  canonical_name?: string;
  canonical_smiles?: string;
  cid?: number | null;
  molecular_formula?: string;
  molecular_weight?: string;
  source?: "curated" | "pubchem";
  error?: string;
}

/**
 * Strictly resolves a user-supplied drug name to a verified canonical name + verified CanonicalSMILES.
 * Fast-paths curated FDA drugs; otherwise queries edge-cached NIH PubChem.
 * Rejects typos, gibberish, or compounds without a real SMILES structure.
 */
export async function resolveCanonicalDrug(
  rawName: string,
  opts?: {
    cache?: Cache | null;
    ctx?: ExecutionContext | null;
    fetchImpl?: FetchLike;
  }
): Promise<DrugResolutionResult> {
  const trimmed = rawName.trim();
  if (!trimmed || trimmed.length > 80) {
    return {
      ok: false,
      error: `Unrecognized drug '${trimmed}'. Check spelling or select from the verified FDA catalog.`,
    };
  }

  const curated = lookupCuratedDrug(trimmed);
  if (curated && curated.canonical_smiles) {
    return {
      ok: true,
      canonical_name: curated.name,
      canonical_smiles: curated.canonical_smiles,
      cid: curated.cid,
      molecular_formula: curated.molecular_formula,
      molecular_weight: curated.molecular_weight,
      source: "curated",
    };
  }

  const info = await fetchPubChemDrugInfo(
    trimmed,
    opts?.cache ?? null,
    opts?.ctx ?? null,
    opts?.fetchImpl ?? fetch
  );
  if (info.verified && info.canonical_smiles) {
    return {
      ok: true,
      canonical_name: info.canonical_name || trimmed,
      canonical_smiles: info.canonical_smiles,
      cid: info.cid,
      molecular_formula: info.molecular_formula,
      molecular_weight: info.molecular_weight,
      source: info.source === "curated" ? "curated" : "pubchem",
    };
  }

  return {
    ok: false,
    error: `Unrecognized drug '${trimmed}'. Check spelling or select from the verified FDA catalog.`,
  };
}

/**
 * Common biomedical gene aliases automatically normalized to official HGNC symbols.
 */
export const GENE_ALIAS_MAP: Record<string, string> = {
  P53: "TP53",
  "PD-L1": "CD274",
  PDL1: "CD274",
  "B7-H1": "CD274",
  B7H1: "CD274",
  SHP2: "PTPN11",
  "SHP-2": "PTPN11",
  HER2: "ERBB2",
  NEU: "ERBB2",
  PD1: "PDCD1",
  "PD-1": "PDCD1",
  P21: "CDKN1A",
  WAF1: "CDKN1A",
  CIP1: "CDKN1A",
  P16: "CDKN2A",
  INK4A: "CDKN2A",
  ARF: "CDKN2A",
  P27: "CDKN1B",
  BIM: "BCL2L11",
  SURVIVIN: "BIRC5",
  KI67: "MKI67",
  "KI-67": "MKI67",
  "CTLA-4": "CTLA4",
  "C-MYC": "MYC",
  CMYC: "MYC",
  "K-RAS": "KRAS",
  "N-RAS": "NRAS",
  "H-RAS": "HRAS",
  "B-RAF": "BRAF",
  "C-MET": "MET",
  FRAP1: "MTOR",
  VEGF: "VEGFA",
  TNFA: "TNF",
  "TNF-ALPHA": "TNF",
  "IFN-GAMMA": "IFNG",
  P50: "NFKB1",
  P65: "RELA",
  "BCL-2": "BCL2",
  "BCL-XL": "BCL2L1",
  BCLXL: "BCL2L1",
  "MCL-1": "MCL1",
  PARP: "PARP1",
  "HIF-1A": "HIF1A",
  NRF2: "NFE2L2",
  STING: "STING1",
  TMEM173: "STING1",
  AMPK: "PRKAA1",
  RB: "RB1",
  PRB: "RB1",
};

/**
 * Built-in fast-path set of verified official HGNC human gene symbols.
 * Supplemented at runtime by the full 19,720-gene HGNC vocabulary (tahoe_genes.json) and MyGene.info.
 */
export const COMMON_HGNC_GENES = new Set<string>([
  "MYC",
  "TP53",
  "KRAS",
  "NRAS",
  "HRAS",
  "BRAF",
  "CD274",
  "PDCD1",
  "CTLA4",
  "EGFR",
  "ERBB2",
  "MET",
  "PTPN11",
  "BCL2",
  "BCL2L1",
  "BCL2L11",
  "MCL1",
  "PARP1",
  "PARP2",
  "BRCA1",
  "BRCA2",
  "MDM2",
  "EZH2",
  "ARID1A",
  "BRD4",
  "KDM6A",
  "STAT1",
  "STAT3",
  "CDKN1A",
  "CDKN1B",
  "CDKN2A",
  "BIRC5",
  "MKI67",
  "TOP2A",
  "CCND1",
  "CCNE1",
  "CDK2",
  "CDK4",
  "CDK6",
  "RB1",
  "PTEN",
  "PIK3CA",
  "AKT1",
  "MTOR",
  "STK11",
  "KEAP1",
  "NFE2L2",
  "HIF1A",
  "VEGFA",
  "TNF",
  "IFNG",
  "NFKB1",
  "RELA",
  "STING1",
  "PRKAA1",
  "DUSP6",
  "TXNIP",
  "GADD45A",
  "BTG2",
  "SESN2",
  "DDIT3",
  "ATF3",
  "FOS",
  "JUN",
  "HLA-A",
  "HLA-B",
  "B2M",
  "ALK",
  "ATM",
  "ATR",
  "BAP1",
  "BTK",
  "CASP3",
  "CASP8",
  "CHEK1",
  "CHEK2",
  "CTNNB1",
  "DNMT1",
  "DNMT3A",
  "E2F1",
  "ESR1",
  "FGFR1",
  "FGFR2",
  "FGFR3",
  "FLT3",
  "HDAC1",
  "HDAC2",
  "HDAC6",
  "IDH1",
  "IDH2",
  "JAK1",
  "JAK2",
  "KIT",
  "MAP2K1",
  "MAP2K2",
  "MAPK1",
  "MAPK3",
  "NOTCH1",
  "NPM1",
  "PDGFRA",
  "PLK1",
  "RET",
  "ROS1",
  "SMAD4",
  "SMARCA4",
  "SRC",
  "TERT",
  "TGFB1",
  "VHL",
  "WEE1",
  "XPO1",
  "YAP1",
]);

export interface GeneInfoPayload {
  verified: boolean;
  symbol: string;
  resolved_from?: string;
  name: string;
  summary: string;
  aliases: string[];
  entrezgene: string | null;
  type_of_gene: string;
  source: "mygene.info" | "fallback";
  links: {
    ncbi: string;
    genecards: string;
    uniprot: string;
    reverse_search: string;
  };
}

/**
 * Edge-cached MyGene.info lookup for an official HGNC symbol or human gene alias.
 */
export async function fetchGeneInfo(
  rawSymbol: string,
  cache: Cache | null,
  ctx?: ExecutionContext | null,
  fetchImpl: FetchLike = fetch
): Promise<GeneInfoPayload> {
  const input = rawSymbol.trim().toUpperCase();
  const mappedAlias = GENE_ALIAS_MAP[input];
  const querySym = mappedAlias || input;

  const cacheKey = new Request(
    `https://cache.virtualcellathome.internal/api/v2/info/gene/${encodeURIComponent(input)}`
  );
  if (cache) {
    try {
      const hit = await cache.match(cacheKey);
      if (hit) return (await hit.json()) as GeneInfoPayload;
    } catch {
      // ignore
    }
  }

  const buildLinks = (sym: string, entrez: string | null) => ({
    ncbi: entrez
      ? `https://www.ncbi.nlm.nih.gov/gene/${encodeURIComponent(entrez)}`
      : `https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(`${sym}[sym]+AND+human[orgn]`)}`,
    genecards: `https://www.genecards.org/cgi-bin/carddisp.pl?gene=${encodeURIComponent(sym)}`,
    uniprot: `https://www.uniprot.org/uniprotkb?query=gene:${encodeURIComponent(sym)}+AND+organism_id:9606`,
    reverse_search: `/gene/${encodeURIComponent(sym)}`,
  });

  try {
    const apiUrl = `https://mygene.info/v3/query?q=${encodeURIComponent(
      `symbol:${querySym} OR alias:${querySym}`
    )}&species=human&fields=symbol,name,summary,alias,entrezgene,type_of_gene&size=5`;
    const upstream = await fetchImpl(apiUrl, {
      headers: {
        Accept: "application/json",
        "User-Agent": "VirtualCellAtHome/0.3 (@advancedsuperintelligence)",
      },
      signal: AbortSignal.timeout(4500),
    });

    if (upstream.ok) {
      const data = (await upstream.json()) as {
        hits?: Array<{
          symbol?: string;
          name?: string;
          summary?: string;
          alias?: string | string[];
          entrezgene?: string | number;
          type_of_gene?: string;
        }>;
      };
      const hits = data.hits ?? [];
      const exactSymbolHit = hits.find((h) => h.symbol && h.symbol.toUpperCase() === querySym);
      const exactAliasHit = hits.find((h) => {
        const list = Array.isArray(h.alias) ? h.alias : typeof h.alias === "string" ? [h.alias] : [];
        return list.some((a) => String(a).toUpperCase() === querySym);
      });
      const matched = exactSymbolHit || exactAliasHit;

      if (matched && matched.symbol) {
        const canonical = matched.symbol.toUpperCase();
        const aliases = Array.isArray(matched.alias)
          ? matched.alias.map(String)
          : typeof matched.alias === "string"
          ? [matched.alias]
          : [];
        const entrez = matched.entrezgene != null ? String(matched.entrezgene) : null;
        const payload: GeneInfoPayload = {
          verified: true,
          symbol: canonical,
          ...(canonical !== input ? { resolved_from: input } : {}),
          name: matched.name || "",
          summary: matched.summary || "No RefSeq summary available for this human gene.",
          aliases,
          entrezgene: entrez,
          type_of_gene: matched.type_of_gene || "unknown",
          source: "mygene.info",
          links: buildLinks(canonical, entrez),
        };
        if (cache) {
          const resp = new Response(JSON.stringify(payload), {
            headers: {
              "Content-Type": "application/json; charset=utf-8",
              "Cache-Control": `public, max-age=${INFO_CACHE_TTL_SECONDS}`,
            },
          });
          if (ctx) ctx.waitUntil(cache.put(cacheKey, resp));
          else await cache.put(cacheKey, resp).catch(() => {});
        }
        return payload;
      }
    }
  } catch {
    // fall through to fallback
  }

  return {
    verified: false,
    symbol: querySym,
    ...(mappedAlias && mappedAlias !== input ? { resolved_from: input } : {}),
    name: "",
    summary: `Live NIH/MyGene.info summary was unavailable for ${querySym}. Use the direct NCBI Gene, GeneCards, or UniProt links to inspect this human gene.`,
    aliases: [],
    entrezgene: null,
    type_of_gene: "unknown",
    source: "fallback",
    links: buildLinks(querySym, null),
  };
}

export interface GeneResolutionResult {
  ok: boolean;
  symbol?: string;
  resolved_from?: string;
  source?: "alias" | "hgnc_vocab" | "common_hgnc" | "mygene.info";
  error?: string;
}

/**
 * Strictly validates and resolves a human HGNC gene symbol.
 * Auto-resolves common aliases (P53 -> TP53, PD-L1 -> CD274, SHP2 -> PTPN11, HER2 -> ERBB2, PD1 -> PDCD1).
 * Checks built-in HGNC set, optional 19,720-gene HGNC vocabulary, and live MyGene.info.
 * Rejects unrecognized / gibberish gene symbols.
 */
export async function resolveCanonicalGene(
  rawSymbol: string,
  opts?: {
    hgncVocab?: ReadonlySet<string> | null;
    cache?: Cache | null;
    ctx?: ExecutionContext | null;
    fetchImpl?: FetchLike;
  }
): Promise<GeneResolutionResult> {
  const cleaned = rawSymbol.trim().toUpperCase();
  if (!cleaned || !GENE_SYMBOL_RE.test(cleaned)) {
    return {
      ok: false,
      error: `Unrecognized HGNC gene symbol '${rawSymbol.trim()}'. Check spelling or select from the 19,720-gene HGNC autocomplete.`,
    };
  }

  const aliasTarget = GENE_ALIAS_MAP[cleaned];
  if (aliasTarget) {
    return {
      ok: true,
      symbol: aliasTarget,
      resolved_from: cleaned,
      source: "alias",
    };
  }

  if (COMMON_HGNC_GENES.has(cleaned)) {
    return { ok: true, symbol: cleaned, source: "common_hgnc" };
  }

  if (opts?.hgncVocab && opts.hgncVocab.has(cleaned)) {
    return { ok: true, symbol: cleaned, source: "hgnc_vocab" };
  }

  const info = await fetchGeneInfo(
    cleaned,
    opts?.cache ?? null,
    opts?.ctx ?? null,
    opts?.fetchImpl ?? fetch
  );
  if (info.verified && info.symbol) {
    return {
      ok: true,
      symbol: info.symbol,
      ...(info.symbol !== cleaned ? { resolved_from: cleaned } : {}),
      source: "mygene.info",
    };
  }

  return {
    ok: false,
    error: `Unrecognized HGNC gene symbol '${cleaned}'. Check spelling or select from the 19,720-gene HGNC autocomplete.`,
  };
}

export interface CellGemmaContextSpec {
  value: string;
  dataset: string;
  cell_context: string;
  depmap_id?: string;
  cellosaur_id?: string;
  baseline_id?: string;
  baseline_sha256?: string;
  baseline_asset?: string;
  requires_capability?: string;
  label: string;
  subtitle: string;
  group: "active" | "healthy" | "organ_immune" | "cancer_clinical";
  active: boolean;
}

export interface VerifiedBaselineSpec {
  dataset: string;
  cell_context: string;
  aliases: string[];
  depmap_id: string | null;
  cellosaur_id: string | null;
  baseline_id: string;
  baseline_sha256: string | null;
  baseline_asset: string;
  requires_capability: string | null;
}

export const VERIFIED_BASELINES: readonly VerifiedBaselineSpec[] = [
  {
    dataset: "tahoe",
    cell_context: "A549",
    aliases: ["a549", "ach-000681", "cvcl_0023"],
    depmap_id: "ACH-000681",
    cellosaur_id: "CVCL_0023",
    baseline_id: "tahoe-default-a549-v1",
    baseline_sha256: null,
    baseline_asset: "/assets/data/tahoe_baseline_0.json",
    requires_capability: null,
  },
  {
    dataset: "k562",
    cell_context: "K562",
    aliases: ["k562", "ach-000551", "cvcl_0004"],
    depmap_id: "ACH-000551",
    cellosaur_id: "CVCL_0004",
    baseline_id: "k562-default-v1",
    baseline_sha256: null,
    baseline_asset: "/assets/data/k562_baseline_0.json",
    requires_capability: null,
  },
  {
    dataset: "tahoe",
    cell_context: "PANC-1",
    aliases: ["panc-1", "panc1", "ach-000164", "cvcl_0480"],
    depmap_id: "ACH-000164",
    cellosaur_id: "CVCL_0480",
    baseline_id: "tahoe-plate5-dmso-ach-000164-v1",
    baseline_sha256: "4adfe3017b1fe6545801904eaefabd061ea739cfedb8602193921f8a292040a0",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000164.json",
    requires_capability: "per_line_baselines_v1",
  },
  {
    dataset: "tahoe",
    cell_context: "MIA PaCa-2",
    aliases: ["mia paca-2", "miapaca-2", "miapaca2", "mia-paca-2", "ach-000601", "cvcl_0428"],
    depmap_id: "ACH-000601",
    cellosaur_id: "CVCL_0428",
    baseline_id: "tahoe-plate5-dmso-ach-000601-v1",
    baseline_sha256: "85e4642c82f1b2b35bdec866a97a26dc512914d7cffc731050984840938d9350",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000601.json",
    requires_capability: "per_line_baselines_v1",
  },
  {
    dataset: "tahoe",
    cell_context: "AsPC-1",
    aliases: ["aspc-1", "aspc1", "ach-000222", "cvcl_0152"],
    depmap_id: "ACH-000222",
    cellosaur_id: "CVCL_0152",
    baseline_id: "tahoe-plate5-dmso-ach-000222-v1",
    baseline_sha256: "f80789598605783837ab575dbffe3073282f0eb14fc3a1afd25ebf0049431de9",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000222.json",
    requires_capability: "per_line_baselines_v1",
  },
  // Versioned v2 PDAC baselines (Google CellGemma Tahoe preprocessing: groups of 20 -> sum -> scale 1,543 -> log1p, seed=42)
  {
    dataset: "tahoe",
    cell_context: "PANC-1",
    aliases: ["panc-1", "panc1", "ach-000164", "cvcl_0480"],
    depmap_id: "ACH-000164",
    cellosaur_id: "CVCL_0480",
    baseline_id: "tahoe-plate5-dmso-ach-000164-v2",
    baseline_sha256: "32b4764ef6a82548eebebe2088280df9adf17463585951f9a5bb80de3391af9e",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000164_v2.json",
    requires_capability: "per_line_baselines_v1",
  },
  {
    dataset: "tahoe",
    cell_context: "MIA PaCa-2",
    aliases: ["mia paca-2", "miapaca-2", "miapaca2", "mia-paca-2", "ach-000601", "cvcl_0428"],
    depmap_id: "ACH-000601",
    cellosaur_id: "CVCL_0428",
    baseline_id: "tahoe-plate5-dmso-ach-000601-v2",
    baseline_sha256: "a041bbf6e4f096673946da49500f59bd033a54ea191f73ae14f0694843dc6621",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000601_v2.json",
    requires_capability: "per_line_baselines_v1",
  },
  {
    dataset: "tahoe",
    cell_context: "AsPC-1",
    aliases: ["aspc-1", "aspc1", "ach-000222", "cvcl_0152"],
    depmap_id: "ACH-000222",
    cellosaur_id: "CVCL_0152",
    baseline_id: "tahoe-plate5-dmso-ach-000222-v2",
    baseline_sha256: "925a5eddbba391b26f8a438f53b9673fb38af6d200022801977baf2a336c2594",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000222_v2.json",
    requires_capability: "per_line_baselines_v1",
  },
  // Versioned v2 A-427 lung adenocarcinoma baseline (Tahoe plate-5 DMSO_TF, 40 cells as 2x20 groups, seed=42)
  {
    dataset: "tahoe",
    cell_context: "A-427",
    aliases: ["a-427", "a427", "ach-000757", "cvcl_1055"],
    depmap_id: "ACH-000757",
    cellosaur_id: "CVCL_1055",
    baseline_id: "tahoe-plate5-dmso-ach-000757-v2",
    baseline_sha256: "fd3983a747c42d3579f2643947440361a3167a3a7ab9596f2e62dc4dc0efe143",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000757_v2.json",
    requires_capability: "per_line_baselines_v1",
  },
];

export function resolveVerifiedBaseline(
  datasetRaw: string,
  cellContextRaw: string,
  requestedBaselineId?: string | null,
  requestedBaselineSha256?: string | null
): { ok: true; spec: VerifiedBaselineSpec } | { ok: false; error: string } {
  const ds = String(datasetRaw || "tahoe").trim().toLowerCase();
  const ctxNorm = String(cellContextRaw || "").trim().toLowerCase();
  const reqId = requestedBaselineId ? requestedBaselineId.trim() : "";

  const candidates = !ctxNorm
    ? VERIFIED_BASELINES.filter((b) => b.dataset === ds && !b.requires_capability)
    : VERIFIED_BASELINES.filter(
        (b) =>
          b.dataset === ds &&
          (b.cell_context.toLowerCase() === ctxNorm || b.aliases.includes(ctxNorm))
      );

  if (candidates.length === 0) {
    const allowed = Array.from(
      new Set(
        VERIFIED_BASELINES.filter((b) => b.dataset === ds).map(
          (b) => `${b.cell_context}${b.depmap_id ? ` (${b.depmap_id})` : ""}`
        )
      )
    ).join(", ");
    return {
      ok: false,
      error: `Unsupported or unverified cell_context '${cellContextRaw}' for dataset '${ds}'. Verified baselines: ${allowed || "none"}.`,
    };
  }

  let matched: VerifiedBaselineSpec | undefined;
  if (reqId) {
    matched = candidates.find((b) => b.baseline_id === reqId);
    if (!matched) {
      return {
        ok: false,
        error: `Baseline ID mismatch for ${candidates[0].cell_context}: expected one of [${candidates.map((c) => c.baseline_id).join(", ")}], got '${reqId}'.`,
      };
    }
  } else {
    // Default to latest versioned baseline for the cell line (last registered entry)
    matched = candidates[candidates.length - 1];
  }

  if (
    requestedBaselineSha256 &&
    requestedBaselineSha256.trim() &&
    matched.baseline_sha256 &&
    requestedBaselineSha256.trim().toLowerCase() !== matched.baseline_sha256.toLowerCase()
  ) {
    return {
      ok: false,
      error: `Baseline SHA-256 mismatch for ${matched.cell_context} (${matched.baseline_id}): expected '${matched.baseline_sha256}', got '${requestedBaselineSha256.trim()}'.`,
    };
  }

  return { ok: true, spec: matched };
}

/**
 * All official google/cellgemma-e4b expression decoder contexts exposed on /run.
 * Active contexts have public baseline control vectors loaded and are runnable immediately.
 * Onboarding contexts already have their ~22 KB decoder inside google/cellgemma-e4b and only
 * need their public baseline control vector onboarded.
 */
export const CELLGEMMA_CONTEXTS: readonly CellGemmaContextSpec[] = [
  // Active Now (Baseline Controls Loaded)
  {
    value: "tahoe|A549",
    dataset: "tahoe",
    cell_context: "A549",
    depmap_id: "ACH-000681",
    baseline_id: "tahoe-default-a549-v1",
    baseline_asset: "/assets/data/tahoe_baseline_0.json",
    label: "A549 Lung Cancer [tahoe]",
    subtitle: "Small-molecule cancer screen",
    group: "active",
    active: true,
  },
  {
    value: "tahoe|PANC-1",
    dataset: "tahoe",
    cell_context: "PANC-1",
    depmap_id: "ACH-000164",
    cellosaur_id: "CVCL_0480",
    baseline_id: "tahoe-plate5-dmso-ach-000164-v1",
    baseline_sha256: "4adfe3017b1fe6545801904eaefabd061ea739cfedb8602193921f8a292040a0",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000164.json",
    requires_capability: "per_line_baselines_v1",
    label: "PANC-1 Pancreatic Ductal Adenocarcinoma (ACH-000164) [tahoe]",
    subtitle: "Tahoe plate 5: 118 vehicle cells in the source pool; v2 uses 100 in groups of 20",
    group: "active",
    active: true,
  },
  {
    value: "tahoe|MIA PaCa-2",
    dataset: "tahoe",
    cell_context: "MIA PaCa-2",
    depmap_id: "ACH-000601",
    cellosaur_id: "CVCL_0428",
    baseline_id: "tahoe-plate5-dmso-ach-000601-v1",
    baseline_sha256: "85e4642c82f1b2b35bdec866a97a26dc512914d7cffc731050984840938d9350",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000601.json",
    requires_capability: "per_line_baselines_v1",
    label: "MIA PaCa-2 Undifferentiated Pancreatic Carcinoma (ACH-000601) [tahoe]",
    subtitle: "Tahoe plate 5: 42 vehicle cells in the source pool; v2 uses 40 in groups of 20",
    group: "active",
    active: true,
  },
  {
    value: "tahoe|AsPC-1",
    dataset: "tahoe",
    cell_context: "AsPC-1",
    depmap_id: "ACH-000222",
    cellosaur_id: "CVCL_0152",
    baseline_id: "tahoe-plate5-dmso-ach-000222-v1",
    baseline_sha256: "f80789598605783837ab575dbffe3073282f0eb14fc3a1afd25ebf0049431de9",
    baseline_asset: "/assets/data/tahoe_baseline_ach-000222.json",
    requires_capability: "per_line_baselines_v1",
    label: "AsPC-1 Pancreatic Ductal Adenocarcinoma (ACH-000222) [tahoe]",
    subtitle: "Tahoe plate 5: 53 vehicle cells in the source pool; v2 uses 40 in groups of 20",
    group: "active",
    active: true,
  },
  {
    value: "k562|K562",
    dataset: "k562",
    cell_context: "K562",
    depmap_id: "ACH-000551",
    baseline_id: "k562-default-v1",
    baseline_asset: "/assets/data/k562_baseline_0.json",
    label: "K562 Leukemia [k562]",
    subtitle: "Genome-scale CRISPRi",
    group: "active",
    active: true,
  },
  // Healthy / Normal Cells (Onboarding)
  {
    value: "rpe1|RPE1",
    dataset: "rpe1",
    cell_context: "RPE1",
    label: "RPE1 Normal Epithelial [rpe1]",
    subtitle: "Retinal pigment epithelial baseline (Replogle)",
    group: "healthy",
    active: false,
  },
  {
    value: "parse|PBMC",
    dataset: "parse",
    cell_context: "PBMC",
    label: "PBMC Healthy Immune [parse]",
    subtitle: "10M healthy donor immune cells (Parse)",
    group: "healthy",
    active: false,
  },
  {
    value: "dong|PBMC",
    dataset: "dong",
    cell_context: "PBMC",
    label: "PBMC Cytokine Response [dong]",
    subtitle: "Primary immune cytokine & CRISPR response (Dong)",
    group: "healthy",
    active: false,
  },
  {
    value: "vcc|H1-hESC",
    dataset: "vcc",
    cell_context: "H1-hESC",
    label: "Human Embryonic Stem Cells [vcc]",
    subtitle: "Arc Virtual Cell Challenge H1-hESC baseline",
    group: "healthy",
    active: false,
  },
  // Organ & Immune (Onboarding)
  {
    value: "hepg2|HepG2",
    dataset: "hepg2",
    cell_context: "HepG2",
    label: "HepG2 Human Liver [hepg2]",
    subtitle: "Hepatocellular metabolism & toxicity (Nadig)",
    group: "organ_immune",
    active: false,
  },
  {
    value: "jurkat|Jurkat",
    dataset: "jurkat",
    cell_context: "Jurkat",
    label: "Jurkat Human T-Cells [jurkat]",
    subtitle: "T-cell receptor & immune signaling (Nadig)",
    group: "organ_immune",
    active: false,
  },
  // Multi-Cancer & Clinical (Onboarding)
  {
    value: "emeraldbay|Multi-Cancer",
    dataset: "emeraldbay",
    cell_context: "Multi-Cancer",
    label: "Multi-Cancer Combo Panel [emeraldbay]",
    subtitle: "Solid-tumor combinatorial drug matrix",
    group: "cancer_clinical",
    active: false,
  },
  {
    value: "sciplex|A549/K562/MCF7",
    dataset: "sciplex",
    cell_context: "A549/K562/MCF7",
    label: "Cancer Dose-Response (A549/K562/MCF7) [sciplex]",
    subtitle: "Nuclear hashing dose-response trajectories",
    group: "cancer_clinical",
    active: false,
  },
  {
    value: "l1000|Broad-Cancer",
    dataset: "l1000",
    cell_context: "Broad-Cancer",
    label: "Broad Bulk Cancer Panel [l1000]",
    subtitle: "LINCS L1000 multi-lineage bulk connectivity",
    group: "cancer_clinical",
    active: false,
  },
  {
    value: "norman|K562",
    dataset: "norman",
    cell_context: "K562",
    label: "Dual-CRISPRa K562 [norman]",
    subtitle: "Combinatorial gene activation epistasis (Norman)",
    group: "cancer_clinical",
    active: false,
  },
  {
    value: "tisch|Patient-Tumor",
    dataset: "tisch",
    cell_context: "Patient-Tumor",
    label: "Clinical Patient Tumors [tisch]",
    subtitle: "Tumor microenvironment patient cohorts (TISCH2)",
    group: "cancer_clinical",
    active: false,
  },
];
