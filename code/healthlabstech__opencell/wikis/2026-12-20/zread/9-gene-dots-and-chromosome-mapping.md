

When CellGemma answers a perturbation question, it returns a ranked list of gene symbols — `+GENE` for switched-on, `-GENE` for switched-off. This page explains how OpenCell turns that flat text list into a spatial map inside the 3D cell: every predicted gene becomes one small bead, coral for up, teal for down, placed deterministically either on its chromosome inside the nucleus (the **gene** view of DNA) or on the organelle where its protein works (the **protein** view). The same gene always lands in the same spot across runs, so two treatments can be compared by eye, and parts of the cell that hold clearly more changed genes than chance are gently tinted.

The feature spans four modules with a strict separation of concerns: `locations.js` holds pure data/statistics functions (no DOM, no three.js), `cellmodel.js` builds the 24 chromosome curves, `genedots.js` owns placement and animation, and `cell3d.js` wires everything into the render scene.

Sources: [genedots.js](src/genedots.js#L1-L4), [locations.js](src/locations.js#L1-L6), [data.js](src/data.js#L26-L58)

## Two Ways to Read a Run: Genes vs. Proteins

`GeneDots.set()` accepts a `mode` parameter that selects one of two fundamentally different mapping strategies. In `"genes"` mode, a gene **is DNA**, so its dot belongs inside the nucleus on the chromosome it lives on, at its real position along that chromosome; genes on mitochondrial DNA (only 13 protein-coding genes in the human genome) are routed to the mitochondria instead. In `"proteins"` mode, the dot marks **where the gene's protein works**, drawn from curated subcellular-location data (Human Protein Atlas first, UniProt for gaps) and mapped onto eight cell compartments.

Sources: [genedots.js](src/genedots.js#L73-L99), [locations.js](src/locations.js#L1-L4), [locations.js](src/locations.js#L60-L65)

| Aspect | `mode: "genes"` | `mode: "proteins"` |
|---|---|---|
| What a dot represents | The gene itself (a stretch of DNA) | Where the gene's protein works |
| Position lookup | `genomePos(table, gene)` → chromosome + position `t` | `locate(table, gene)` → main compartment |
| 3D placement | Point on a chromosome curve (`curves[index].getPointAt(t)`) inside the nucleus | Hash-selected slot from a per-compartment point pool |
| mtDNA handling | Placed on a mitochondrion surface | Mitochondrial compartment pool |
| Unplaceable genes | Skipped (no chromosome entry) | Skipped (no known location) |
| Analysis returned | `genomeSummary` (per-chromosome histogram) | `analyzeRun` (enrichment test → standout tinting) |
| Dot scale | × 1.25 (slightly larger, DNA reads smaller) | × 1 |

Sources: [genedots.js](src/genedots.js#L75-L77), [genedots.js](src/genedots.js#L87-L99)

Both modes share one rendering budget: a single `THREE.InstancedMesh` of low-poly spheres capped at **1200 instances** with `DynamicDrawUsage`, so tens of thousands of candidate genes collapse into one draw call. Placement priority follows the model's ranking — once the instance budget is exhausted, lower-ranked genes are silently dropped, meaning the most-changed genes always win the space.

Sources: [genedots.js](src/genedots.js#L14-L28), [genedots.js](src/genedots.js#L83-L84)

## The Data Layer: Bit-Packed Coordinates in `locations.js`

All gene→place knowledge travels through one lookup table written ahead of time by `scripts/build-locations.mjs`; the runtime never fetches location data itself, it only decodes integers. The table carries two parallel maps: `table.g` (gene → subcellular location) and `table.c` (gene → chromosome coordinate), plus background counts `table.bg` / `table.bgBy[dataset]` used for statistics.

Sources: [locations.js](src/locations.js#L55-L59), [locations.js](src/locations.js#L108-L112)

**Protein location encoding** packs four facts into a single integer per gene: the main compartment (3 bits, values 0–7), a bitmask of secondary compartments (8 bits), a reliability grade (2 bits: Uncertain / Approved / Supported / Enhanced), and the data source (1 bit: Human Protein Atlas or UniProt). `locate()` upper-cases the gene symbol, reads the integer, and `decodeLoc()` unpacks it — a design compact enough to ship in a JSON file yet expressive enough for the gene card, which gets its caption text from `placeText()`.

Sources: [locations.js](src/locations.js#L46-L53), [locations.js](src/locations.js#L55-L59), [genedots.js](src/genedots.js#L159-L165)

**Chromosome encoding** follows the same philosophy. The 24 nuclear chromosomes (`1`–`22`, `X`, `Y`) have their real GRCh38 lengths in base pairs hard-coded in `CHROM_LEN`; `MT = 24` is a virtual index for mitochondrial DNA. `encodeChrom()` compresses a gene to `chromosomeIndex * 1024 + round(start / length * 1023)` — ten bits of position along the chromosome — and `genomePos()` decodes it back into `{ chrom, index, t, mt }` where `t ∈ [0, 1]` is the fractional position along the chromosome.

Sources: [locations.js](src/locations.js#L61-L71), [locations.js](src/locations.js#L72-L77)

```mermaid
graph LR
    subgraph build["Prebuilt table (scripts/build-locations.mjs)"]
        T["table.g: GENE → location int (14 bits)<br/>table.c: GENE → chrom int (index×1024 + t)<br/>table.bg / bgBy: background counts"]
    end
    subgraph pure["locations.js (pure functions)"]
        LOC["locate()"] --> DEC["decodeLoc()"]
        GP["genomePos()"] --> GS["genomeSummary()"]
        AR["analyzeRun()"] --> ST["standouts()"]
    end
    subgraph three["genedots.js (three.js)"]
        GD["GeneDots.set()"]
    end
    T --> LOC --> GD
    T --> GP --> GD
    T --> AR
    ST -->|"tint targets"| GD
```

Sources: [locations.js](src/locations.js#L8-L16), [genedots.js](src/genedots.js#L7)

## Building the 24 Chromosome Strands

The gene view needs something physical to attach dots to. `chromosomeStrands()` in `cellmodel.js` generates one `THREE.CatmullRomCurve3` per nuclear chromosome, coiled inside the nucleus volume. The design mirrors real biology where chromosomes occupy discrete **territories**: each strand's territory centre is spread over a sphere shell using the golden angle (`th = k · π · (3 − √5)`), scaled to 40% of the nucleus radius and clamped below the cut plane so the opened nucleus doesn't hide it.

Sources: [cellmodel.js](src/cellmodel.js#L261-L270)

Each strand is then grown as a bounded random walk of 16 points. Strand length is proportional to the chromosome's real base-pair length (`L = (0.9 + 1.5 · len/maxLen) · R`), chromosome 1 coils much farther than chromosome 21. Three constraints shape the walk: points reflect off a boundary sphere at `0.8R`, stay below the cut height, and are pushed away from the nucleolus sitting at the centre. The result is converted to a centripetal Catmull-Rom curve and rendered as thin tubes whose radius also scales with chromosome size (0.0045–0.008), tinted with subtle per-strand HSL variation so neighbouring territories stay distinguishable.

Sources: [cellmodel.js](src/cellmodel.js#L271-L283)

The source comment is explicit about the trade-off: *"Schematic: real chromosomes are not drawn as separate tubes; this is an honest picture of 'inside the nucleus, on its chromosome'."* A gene at 30% along chromosome 14 lands at `curves[13].getPointAt(0.3)`, transformed by the nucleus group's `nucRoot.matrix` so it inherits the nucleus position in the cell. This is what makes the chromosome map faithful in ordering and proportion without pretending to be a karyotype render.

Sources: [cellmodel.js](src/cellmodel.js#L261-L263), [genedots.js](src/genedots.js#L88-L91)

## Deterministic Placement: Hash → Pool Slot

For the protein view, candidate attachment points are **sampled once** from the real organelle meshes using `MeshSurfaceSampler`, then reused for every run. The pools are filtered by surface normal so dots sit on visible faces — ER dots only on upward-facing folds, Golgi on the stack's upper surfaces, nucleus-pool points kept away from the nucleolus. Cytosol dots are not sampled at all: 700 points are rejection-sampled on the cytoplasm floor, skipping the Golgi's angular sector and any position within 0.3 units of a mitochondrion.

Sources: [genedots.js](src/genedots.js#L30-L70)

| Pool | Source geometry | Spots | Placement rule |
|---|---|---|---|
| `nucleus` | Opened nucleus mesh | 1000 | Upper hemisphere, clear of nucleolus |
| `er` | ER ribbon mesh | 700 | Normal.y > 0.15 (visible folds) |
| `golgi` | Golgi mesh | 500 | Normal.y > −0.1 |
| `mito` | Each mitochondrion mesh | 260 each | Any face; also used for mtDNA genes |
| `vesicles` | Sphere surfaces | 40 per vesicle | Random outward directions |
| `surface` | Shell ring r = 0.925–0.935 | 700 | Just inside the glass wall |
| `cytoskeleton` | Ring r = 0.87–0.90 | 300 | Cortex band |
| `cytosol` | Cytoplasm floor | 700 | Avoids Golgi sector + mitochondria |

Sources: [genedots.js](src/genedots.js#L43-L70)

The placement itself is **seeded by gene name, not by randomness**. An FNV-1a hash of the gene symbol modulo the pool length picks the initial slot; on collision, the index probes forward with a prime step of 7919 until a free slot is found. Because the hash is a pure function of the gene name and the pools are rebuilt identically every time, *GPNMB always lands on the same ER patch* — the property that makes before/after comparison valid. Each dot is then offset slightly outward along its surface normal (`size × 0.55`) so it reads as sitting *on* the membrane rather than inside it.

Sources: [genedots.js](src/genedots.js#L6-L12), [genedots.js](src/genedots.js#L94-L99)

> [!TIP]
> Any change to pool sizes or sampling seeds silently reshuffles every protein dot's position — the determinism contract is "same gene → same slot", and it only holds as long as `buildPools()` output is bit-identical between runs. The seed is hard-coded (`rng(11)`) precisely for this.

## Visual Encoding: Rank, Size, and Staggered Birth

Dot size encodes the model's confidence ordering. Within each direction, `strength = (1 − rank/total)^0.8` maps the ranked position to a scale between roughly 0.006 and 0.018 scene units — the most-changed gene is nearly 4× the diameter of a marginal one. Colors come from two constants shared with the palette's accent family: coral `#D4574E` for up-regulated, teal `#1F8A7A` for down-regulated.

Sources: [genedots.js](src/genedots.js#L9-L11), [genedots.js](src/genedots.js#L82-L85)

Dots do not pop in simultaneously. Each instance gets a birth timestamp `now + 0.15 + (i % 97) × 0.012 + CID[id] × 0.04`, staggering growth across instances and adding a small delay per compartment — so dots appear to sweep across the cell from one organelle to the next. `update()` runs a cubic ease over 0.55 seconds from scale 0.0001 to full size, and reports `animating` false once every dot has settled, which lets the on-demand render loop go back to sleep (covered in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes)).

Sources: [genedots.js](src/genedots.js#L100-L107), [genedots.js](src/genedots.js#L128-L144)

## Enrichment Statistics: Which Parts Stand Out

Raw counts would be misleading — the nucleus holds about 46% of all genes, so every treatment would look nuclear-heavy. Instead, `analyzeRun()` compares observed per-compartment counts against an **expected** count under a hypergeometric model: drawing `n` placed genes from a background of `N`, of which `K` belong to the compartment. Crucially, the background defaults to *the model's own gene list for the dataset* (`table.bgBy[dataset]`) when available, not all human genes — a fairer denominator.

Sources: [locations.js](src/locations.js#L1-L6), [locations.js](src/locations.js#L108-L118)

| Threshold | Value | Purpose |
|---|---|---|
| Adjusted p-value (q) | < 0.05 | Benjamini-Hochberg false-discovery control across 8 compartments × 2 directions |
| Observed count | ≥ 5 | Avoids celebrating tiny samples |
| Surplus over chance | count − expected ≥ 2.5 | Requires a meaningful margin, not just statistical noise |

Sources: [locations.js](src/locations.js#L118-L125)

`hyperUpper()` computes the survival function P(X ≥ k) entirely in log-space with a memoised log-factorial table, avoiding floating-point underflow for the large binomial coefficients involved. `standouts()` then picks, per compartment, the direction with the higher fold-enrichment. Back in `genedots.js`, `tintFrom()` converts each standout into a material tint whose strength scales with fold (`k = (fold − 1.4) / 3.2`, clamped), and `update()` smoothly lerps every registered organelle material toward that color — so a treatment that hits surface markers literally paints the membrane coral.

Sources: [locations.js](src/locations.js#L88-L106), [locations.js](src/locations.js#L132-L140), [genedots.js](src/genedots.js#L120-L127), [genedots.js](src/genedots.js#L146-L157)

## Integration in the 3D Scene

`CellScene` owns the wiring. During construction, `buildDots()` instantiates `GeneDots` with a refs bundle: the cell group, the nucleus root transform, **the chromosome curves**, the cytoplasm floor height, the ER/Golgi/mitochondria meshes, vesicle spots, and the tint material registry. When a run completes, `setGeneDots()` refreshes world matrices, temporarily forces the opened-nucleus mesh visible (so curve transforms are correct even if the nucleus is currently shown closed), places the dots, and restores visibility.

Sources: [cell3d.js](src/cell3d.js#L14-L16), [cell3d.js](src/cell3d.js#L354-L359), [cell3d.js](src/cell3d.js#L360-L368)

| `CellScene` API | Signature | Role |
|---|---|---|
| `setGeneDots` | `(table, up, down, dataset, mode) → analysis` | Place dots for a run; caches `dotRun` for mode switches |
| `setDotMode` | `(mode) → analysis` | Toggle `"genes"` / `"proteins"`; re-places and re-focuses the selected gene |
| `clearGeneDots` | `()` | Reset instance count and analysis |
| `dotWorld` | `(gene, out) → Vector3` | Cell-world position of a gene's dot, for labels and camera focus |

Sources: [cell3d.js](src/cell3d.js#L360-L372)

```mermaid
graph TD
    subgraph scene["CellScene — cell3d.js"]
        API["setGeneDots / setDotMode / dotWorld"]
        CC["chromCurves (from chromosomeStrands)"]
        NR["nucRoot matrix"]
        TM["tintMats registry"]
    end
    subgraph gd["GeneDots — genedots.js"]
        SET["set() — place + analyze"]
        UPD["update() — grow / tint / settle"]
        IM["InstancedMesh ≤ 1200"]
    end
    subgraph loc["locations.js — pure functions"]
        FN["locate · genomePos · analyzeRun · standouts"]
    end
    API -->|"refs + cached run"| SET
    CC -->|"curves[i].getPointAt(t)"| SET
    NR -->|"world transform"| SET
    SET --> FN
    SET --> IM
    FN -->|"analysis"| API
    FN -->|"standouts → tint targets"| UPD
    TM -->|"material color lerp"| UPD
```

Sources: [cell3d.js](src/cell3d.js#L369-L372), [genedots.js](src/genedots.js#L73-L111)

Two companion views complete the story of "where is this gene": the nucleus close-up (`buildNucleusBowl`) renders the envelope, pore complexes and packed chromatin that gene dots live among when you zoom in, and the DNA dissection shows a double helix with one gene segment lit in accent coral — the pedagogical bridge between "a dot on a chromosome" and "a stretch of DNA that turns on".

Sources: [nucleusbowl.js](src/nucleusbowl.js#L1-L12), [detail3d.js](src/detail3d.js#L98-L124)

> [!TIP]
> The genes/proteins duality is also the UI's honesty mechanism: the DNA view answers "what did the model say?" (it has one token per gene), while the protein view answers "what does that mean for the cell?" — and compartments like lysosome or Golgi are labelled "shown for orientation" because CellGemma does not model them directly.

## Where to Go Next

The geometry these dots attach to — SDF-derived organelles and the cut-open cell — is covered in [SDF Geometry Engine](7-sdf-geometry-engine) and [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles). To see where the ranked `up`/`down` gene lists actually come from, continue to [Live Run Pipeline & Results](14-live-run-pipeline-and-results) and [Gene Cards & Live Sources](18-gene-cards-and-live-sources). The animation-settling behaviour that lets gene dots coexist with an idle render loop is detailed in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes), and the DOM layer that renders gene cards and captions is unpacked in [Framework-Free UI Architecture](10-framework-free-ui-architecture).