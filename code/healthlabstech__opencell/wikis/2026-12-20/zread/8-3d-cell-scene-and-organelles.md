

This page documents how OpenCell composes its interactive 3D cell: the module map that turns a palette of colors into a cut-open, explorable cell, the layer system that animates between views, the organelle inventory with its geometry and material recipes, the dissected "detail" models, and the render pipeline that keeps it smooth on ordinary hardware. It sits between the raymarching math of [SDF Geometry Engine](7-sdf-geometry-engine) and the gene visualization of [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping).

Sources: [cell3d.js](src/cell3d.js#L1-L22), [cellmodel.js](src/cellmodel.js#L1-L4)

## Architectural Position: One Orchestrator, Six Building Blocks

The scene follows a strict producer/consumer split. `CellScene` (in `cell3d.js`, ~1,200 lines) is the single orchestrator: it owns the renderer, camera, view state, and DOM annotations, and it delegates all shape-building and material-making to focused modules. `cellmodel.js` holds the layout constants and the whole-cell geometry (membrane, nucleus, ER, Golgi, mitochondria, vesicles), `clay.js` holds the material recipes, `palette.js` is the single source of color, and `detail3d.js`/`nucleusbowl.js` build the standalone "dissected part" models. Notably, `organelles.js` enforces a purity rule stated in its header — every builder returns plain geometry in a local frame and "nothing here touches materials or the scene"; the scene consumes only its `placeInstances` instancing helper.

Sources: [cell3d.js](src/cell3d.js#L9-L16), [organelles.js](src/organelles.js#L4-L5), [organelles.js](src/organelles.js#L146-L150), [palette.js](src/palette.js#L1-L3)

```mermaid
graph TD
    CS["CellScene — cell3d.js<br/>orchestrator, views, pins, lens"]
    CS --> CM["cellmodel.js<br/>LAYOUT + whole-cell geometry"]
    CS --> ORG["organelles.js<br/>placeInstances"]
    CS --> DET["detail3d.js<br/>buildDetails dissected parts"]
    CS --> NB["nucleusbowl.js<br/>buildNucleusBowl"]
    CS --> GD["genedots.js<br/>GeneDots"]
    CS --> CL["clay.js<br/>clay / glassSkin / frosted"]
    CS --> PAL["palette.js<br/>one color source"]
    DET --> NB
    DET --> CM
    CM --> SDF["sdf.js<br/>meshSDF / arc2 / extrude"]
    CM --> PAL
    CL --> PAL
```

Every geometry module depends on Three.js and `mergeGeometries` from its utilities; only `cellmodel.js` reaches into `sdf.js`, keeping the raymarching math in one place (covered in [SDF Geometry Engine](7-sdf-geometry-engine)).

Sources: [cellmodel.js](src/cellmodel.js#L5-L7), [organelles.js](src/organelles.js#L1-L2)

## The CellScene Constructor: A Fixed Assembly Order

The `CellScene` constructor configures the renderer first — antialiasing off (multisampling is handled by the post-processing chain instead), `NeutralToneMapping` at 0.92 exposure, sRGB output, and **local clipping planes enabled**, which the entire cut-away mechanism relies on. The background color is computed backwards: a linear RGB value is chosen so that after tone mapping it lands exactly on the page's `#F3F3F3`, making the canvas seamless with the document. A synthetic "studio" scene — a big top softbox, two side strips, a warm kicker and a floor disc — is baked into an environment map via `PMREMGenerator`, so all surfaces catch believable photographic light with zero image assets.

Sources: [cell3d.js](src/cell3d.js#L134-L157), [cell3d.js](src/cell3d.js#L111-L128)

After camera setup (30° FOV, damped OrbitControls with pan disabled and distance clamped to 1.6–9), the constructor wires the signature interaction: a **sway mode** where the cell gently oscillates so the cut stays in view, stopped permanently the moment the user grabs the controls — and deliberately hooked to the `start` event rather than `change`, because the slow turn itself would otherwise report change every frame and keep the scene awake forever. Lighting is one strong key light aimed through the cut-away corner plus a cool rim and a hemisphere fill; real-time shadow maps are disabled entirely (a documented cost decision), with ambient occlusion and a painted shadow pool standing in. State containers are initialized next — layer opacities, clip planes, target/current pairs for `marker`/`attach`/`health`, cell size and nucleus ratio — before the build sequence runs in fixed order: `buildShells → buildMarkers → buildCytoplasm → buildNucleus → buildTCells → buildPoke → buildShadow → buildDots → buildPins`, then the default style is applied, picking is bound, the render pipeline is finished, and the animation loop starts.

Sources: [cell3d.js](src/cell3d.js#L159-L198), [cell3d.js](src/cell3d.js#L164-L167), [cell3d.js](src/cell3d.js#L146-L148), [cell3d.js](src/cell3d.js#L200-L219)

## Layer System and the Cut-Away Grammar

Everything visible belongs to one of five named layers — `membrane`, `cytoplasm`, `nucleus`, `genes`, `detail` — declared once in the constructor's `fadeables` map. Every material passes through `register(layer, mat, opts)`, which stamps it with the scene's three clipping planes, a `layer` tag, a `part` tag, and baseline opacity/emissive values. This single mechanism powers three behaviors at once: the octant cut-away, the cross-fades between views, and per-part highlight targeting. Picking works the same way — `pick(mesh, part)` tags meshes so raycasts can report which organelle was clicked.

Sources: [cell3d.js](src/cell3d.js#L184-L198), [cell3d.js](src/cell3d.js#L292-L305)

The cut itself is geometrically simple and robust: **three planes facing down the +x, +y and +z axes** clip any fragment where all three coordinates exceed the plane constant — i.e. one octant of the cell is sliced away, revealing the interior. The constant `cutCur` is animated per frame toward the active view's target, so cutting is a smooth motion, not a toggle. The four canonical views are pure data in a `VIEWS` table: a cut depth, an "open" amount (how far the lid lifts), a camera polar angle, a distance, and the five layer opacities.

Sources: [cell3d.js](src/cell3d.js#L188-L190), [cell3d.js](src/cell3d.js#L43-L48)

| View | cut | open | polar | dist | membrane | cytoplasm | nucleus | genes | detail |
|---|---|---|---|---|---|---|---|---|---|
| `whole` | 1.4 | 0 | 0.66 | 5.6 | 1.0 | 1.0 | 1.0 | 1.0 | 0 |
| `cut` | 1.4 | 1 | 0.84 | 5.4 | 1.0 | 1.0 | 1.0 | 1.0 | 0 |
| `dna` | 1.4 | 1 | 0.80 | 3.4 | 0.1 | 0.16 | 1.0 | 1.0 | 0 |
| `focus` | −0.1 | 0 | per-part | 5.2 | 0 | 0 | 0 | 0 | 1 |

Sources: [cell3d.js](src/cell3d.js#L38-L48)

The per-frame `tick()` blends everything continuously: each layer's opacity lerps toward its view target, `cutCur` chases the view's cut value, and the whole-cell shell choreographs a three-stage transition — below 0.4% open the full sphere shows; past 4% the bowl appears with the lid lifting up-and-back while rotating and fading out; the cytoplasm fill simultaneously shifts from "faint haze seen through glass" (opacity ≈ 0.08) to "the floor the organelles sit on" (≈ 0.20). The nucleus swaps forms at 35% openness: whole envelope hidden, opened bowl and its chromosome strands revealed. In the `focus` view, all whole-cell layers fade to zero and the `detail` layer (the dissected models, below) fades in instead, with per-part camera distances and polar angles pre-tuned in `FOCUS_DIST`/`FOCUS_POLAR`.

Sources: [cell3d.js](src/cell3d.js#L971-L1017), [cell3d.js](src/cell3d.js#L1002-L1017), [cell3d.js](src/cell3d.js#L38-L41)

> [!TIP]
> The health state is painted, not modeled: every frame, the cytoplasm fill's color is lerped toward a desaturated `SICK` color proportional to `(1 − health) × 0.6`, and the whole cell's scale tracks `0.72 + 0.28 × health`. A dying cell thus shrinks and grays with zero extra geometry.

Sources: [cell3d.js](src/cell3d.js#L40), [cell3d.js](src/cell3d.js#L1024-L1031)

## Organelle Inventory: Layout, Geometry, Materials

The cell's composition is fixed by `LAYOUT` in `cellmodel.js`: a unit-radius sphere (R=1, wall 0.06) with a cytoplasm floor at y = −0.12, a nucleus of radius 0.34 sunk to (0, −0.12, 0), and two mitochondria at hand-placed positions and yaw angles. All organelles "lie in a layer around the middle, half sunk in the cytoplasm", so the cell reads correctly from above like the design renders. Every geometry function receives a deterministic seeded RNG, so the cell is identical on every load — important for tests and for stable callout anchors.

Sources: [cellmodel.js](src/cellmodel.js#L1-L19), [cellmodel.js](src/cellmodel.js#L12-L19)

`buildCytoplasm()` assembles the interior from the cellmodel builders. Each row of the table below is one organelle family, its geometry source, its registered material, and its extras:

| Part id | Geometry source | Material (via `register`) | Extras |
|---|---|---|---|
| `mito` | `mitoGeometry()` — SDF capsule shell + cream matrix | `clay(P.mito)` + `clay(P.mitoMatrix)` | 2 instances from `LAYOUT.mitos`, scaled 1.22×, slow drift per instance |
| `er` | `erGeometry()` — 4 arc rings of pleated ribbons | `clay(P.er)` | ~600 ribosome beads (`InstancedMesh` + `placeInstances`), 7 smooth-ER tubes from `tubeGeometry()` |
| `golgi` | `golgiGeometry()` — 4 swollen cisternae, front-right | `clay(P.golgi)` | Budding vesicles as an instanced sphere cloud (`clay(P.vesSage)`) |
| `lyso` | `vesicleSpots()` — hand-placed positions in 4 color groups | `clay` cream / blue / sage | Free vesicles doubling as lysosomes; collected into `vesSpots` for gene dots |
| `nucleus` | `nucleusGeometry()` / `nucleusBowlGeometry(NUC_CUT=0.3)` | `clay(P.nucleus, { pits: 0.012 })` | `nucWhole` ↔ `nucOpen` swap + nucleolus + chromosome strands |
| `marker` | stalk cylinder + head sphere ×170 | accent-red Standard/Physical | Fibonacci-sphere distribution over the membrane, wobble-following |
| `dna` | 64 random-walk `CatmullRomCurve3` tubes | `MeshStandardMaterial` (DNA color) | Per-strand halo meshes for gene glow; centroids reused as callout anchors |

Sources: [cell3d.js](src/cell3d.js#L414-L470), [cell3d.js](src/cell3d.js#L472-L520), [cell3d.js](src/cell3d.js#L375-L393)

The whole-cell ER and Golgi are not modeled with meshes-by-hand: they are **3D SDF fields rasterized by `meshSDF`**, with the 2D distance-to-ribbon field pre-sampled into a grid and bilinearly filtered at mesh time. This is sound because the walls are vertically extruded, so the expensive part of the distance depends only on (x, z).

> [!TIP]
> `field2D` is the load-bearing performance trick of the whole-cell geometry: it evaluates each ribbon's arc-distance once on a ~0.006-step grid and turns a multi-ring SDF query into two array lookups plus a bilinear blend. The mitochondrion, being a closed capsule composite, is instead raymarched directly by `meshSDF` at a 0.0058 step — a deliberate per-shape cost/quality split.

Sources: [cellmodel.js](src/cellmodel.js#L68-L80), [cellmodel.js](src/cellmodel.js#L83-L123), [cellmodel.js](src/cellmodel.js#L165-L184)

Two finishing touches make the surfaces feel organic rather than mathematical: `wobble()` displaces membrane vertices by a low-amplitude sinusoidal field ("a slow, irregular swell so the skin is not a perfect ball"), and the same wobble is mirrored in a vertex-shader patch (`patchWobble`) driven by the shared `uTime` uniform so skin and markers deform together; a matching `wobbleDepth` material keeps the shadow pass consistent. The Golgi's rims swell at their ends via a sixth-power curve on the arc parameter, and its vesicles bud probabilistically from cisternae tips — small touches, all seeded.

Sources: [cellmodel.js](src/cellmodel.js#L22-L31), [cell3d.js](src/cell3d.js#L307-L331), [cellmodel.js](src/cellmodel.js#L141-L160)

## The Nucleus: Three Forms, One Bowl

The nucleus appears in three forms across the scene. *Whole*: an envelope sphere with a nucleolus, used in the closed views. *Open quarter*: `nucleusBowlGeometry` removes the front-left quarter above `NUC_CUT = 0.3` of the radius so chromosome strands (built from `CHROM_LEN` in `locations.js`) are visible from above in the `cut`/`dna` views. *Bowl close-up*: `buildNucleusBowl` in `nucleusbowl.js` builds a standalone unit-sphere model — a two-skinned envelope lathed with a rounded lip, 120 worm-like chromatin coils packed below the cut plane and routed around the nucleolus, a cream nucleolus, and pore complexes rendered as 12 instanced beads each ringed by 8 satellite beads. It returns a dict of label anchors (`envelope`, `pore`, `nucleolus`, `chromatin`) so annotations can be pinned to real geometry.

Sources: [cell3d.js](src/cell3d.js#L39), [cell3d.js](src/cell3d.js#L476-L492), [nucleusbowl.js](src/nucleusbowl.js#L1-L10), [nucleusbowl.js](src/nucleusbowl.js#L14-L58)

Inside the whole-cell nucleus, 64 chromatin strands are generated by a seeded random walk — each step adds a random direction, the walk is reeled back inside `R × 0.8`, and start points must clear the nucleolus by `0.4R`. Each strand is a thin tube plus a fatter transparent "halo" tube, and its centroid is stored; `setGenes()` later binds gene callouts to the *nearest unused* strand centroids and drives per-strand color/emissive animation in `tick()` (the gene-dot system itself is documented in [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping)).

Sources: [cell3d.js](src/cell3d.js#L494-L518), [cell3d.js](src/cell3d.js#L615-L647)

## Dissected Detail Models: `buildDetails`

The `focus` view swaps the whole cell for purpose-built, textbook-annotated models. `buildDetails(host)` constructs all seven at startup in a unit sphere at the origin — "so the same lights and camera work for all of them" — with sizes in labels taken from textbook values. Materials are the same `clay` recipes (glossiness overrides deliberately stripped), and every material is registered through the injected `host.register("detail", …)`, so the scene's layer/clipping machinery applies uniformly. Each part declares a `pins` array of `{ text, pos }` label anchors, and one part (lysosome) is `cuttable`.

| Part id | Model construction | Pins (annotation text) | Cuttable |
|---|---|---|---|
| `mito` | `mitoGeometry` shell + matrix, scaled 3.3×, rotated | Outer membrane · Cristae: folds that make ATP · Matrix | no |
| `er` | `erPatchGeometry` walls + ribosome `InstancedMesh` | Ribosomes: they build proteins · Folded sheets | no |
| `golgi` | `golgiGeometry` + vesicle instances, recentered & scaled 2.5× | Stacked sacs · Vesicles: packages leaving | no |
| `lyso` | Membrane sphere + inner fill (BackSide) + 70 enzyme instances | Membrane · Enzymes that break things down · Acid inside, pH 4.5–5 | **yes** |
| `nucleus` | `buildNucleusBowl`, scaled 1.05×, offset y +0.25 | Envelope: two membranes · Pore: ~100 nm gate · Nucleolus · Chromatin | no |
| `dna` | Double helix (4.2 turns, H 2.5, R 0.27), 46 colored base-pair rungs, one emissive "hot" gene segment | Backbone · Base pairs: A with T, C with G · A gene: one stretch of DNA | no |
| `membrane` | Lipid bilayer: 24×22 grid of head spheres + paired tail cylinders (both leaflets), 3 gaps with receptor proteins (2 accent = CAR-T marker, 1 grey) | Marker protein: what CAR T cells grab · Heads face the water · Tails face each other, 7–10 nm | no |

Sources: [detail3d.js](src/detail3d.js#L13-L19), [detail3d.js](src/detail3d.js#L23-L83), [detail3d.js](src/detail3d.js#L86-L159)

These models get double duty: `lensSceneFor(id)` reuses `buildDetails` (with a pass-through `register`) to render one-shot close-up scenes for the gene magnifier — the same `mito`/`er`/`golgi`/`lyso`/`membrane` groups drop into a private scene with a single highlighted "gene bead" and a white halo ring, rendered once into a 640×640 offscreen target and composited as a circular lens overlay. Labels for the focus view are laid out by `layoutDetailLabels`, which splits anchors into left/right columns beside the part and stacks them with a minimum gap, drawing SVG leader lines so nothing overlaps or leaves the screen.

Sources: [cell3d.js](src/cell3d.js#L724-L765), [cell3d.js](src/cell3d.js#L1107-L1128)

## The Material System: Clay, Glass, Frosted

`clay.js` implements the visual identity with three shader-patched `MeshPhysicalMaterial` factories. `clay()` gives organelles their matte, hand-modeled look: a procedural value-noise height field evaluated in **object space** and converted to normal perturbation via screen-space derivatives (`dFdx`/`dFdy`, the same trick as bump maps), so it needs no textures or UVs and stays anchored when objects move. Parameters `grain`, `lump` and `pits` control fine tooth, hand-made unevenness, and pore dimples respectively; the grain deliberately fades toward the silhouette, where screen-space slopes would blow up into sparkle artifacts. `glassSkin()` renders the membrane: an almost invisible body with a Fresnel-ramped edge that reads as a cool blue-grey band with a bright line — how thick glass actually reads on a light page. `glass()` (refractive, IOR 1.42) and `frosted()` (the cytoplasm recipe) round out the palette for other scene compositions.

Sources: [clay.js](src/clay.js#L1-L3), [clay.js](src/clay.js#L30-L50), [clay.js](src/clay.js#L54-L75), [clay.js](src/clay.js#L78-L93)

| Factory | Signature look | Key defaults | Scene usage |
|---|---|---|---|
| `clay(color, opts)` | Matte clay, procedural grain/lump/pits | roughness 0.72, sheen 0.35 | Every organelle, cytoplasm fill, detail models |
| `glassSkin(opts)` | Invisible body + Fresnel edge band | body 0.025, edge 1.4, depthWrite off | Membrane full/bowl/lid |
| `glass(opts)` | Thick refractive glass | transmission 1, ior 1.42 | Available recipe (not used by `CellScene` itself) |
| `frosted(opts)` | Pale frosted fill | transmission 0.75, ior 1.33 | Available recipe (the scene's fill is a clay variant) |

Sources: [clay.js](src/clay.js#L30-L93), [cell3d.js](src/cell3d.js#L334-L351)

Both patched materials set a `customProgramCacheKey`, so Three.js compiles one program per recipe instead of per material instance — important with hundreds of registered materials. Color is never hardcoded at call sites: `palette.js` exports the single `P` dict (coral accent `#D4574E` reserved for "the one thing that changes", muted periwinkle/sage/off-white for anatomy), consumed by materials, legend chips and label dots alike.

Sources: [clay.js](src/clay.js#L48), [clay.js](src/clay.js#L73), [palette.js](src/palette.js#L1-L15)

## Render Pipeline and Adaptive Quality

The post-processing chain is: `RenderPass` → a `Toggle` pass → `GTAOPass` → another `Toggle` → `OutputPass`, onto a half-float multisampled target. The `Toggle`s sandwich the AO pass with a visibility swap: the glass skin, faded layers, and the texture background are hidden for the AO geometry pass (glass is not occluding geometry, and a background plane would be misread as depth), then restored — fixing both a "pale ghost" artifact in the cut corner and background contamination. GTAO itself runs at 60% resolution with its normal material inheriting the scene's clip planes, and its `blendIntensity` of 0.62 "keeps the form" in the folds now that cast shadows are off.

Sources: [cell3d.js](src/cell3d.js#L222-L272), [cell3d.js](src/cell3d.js#L129-L132), [cell3d.js](src/cell3d.js#L249-L267)

```mermaid
flowchart LR
    RP["RenderPass"] --> T1["Toggle: hide glass,<br/>faded layers, background"]
    T1 --> AO["GTAOPass at 0.6x resolution,<br/>clipped normals"]
    AO --> T2["Toggle: restore visibility"]
    T2 --> OUT["OutputPass<br/>NeutralToneMapping, sRGB"]
```

Quality degrades adaptively in two ways. URL parameters set it deterministically for tests (`?q=lo` → level 1, `?q=mid` → 2), and `watchSpeed()` monitors frame deltas — counting frames slower than 42 ms and stepping one quality level down after 70 of them, while explicitly ignoring very long frames (> 250 ms) since those mean a hidden or throttled tab, not a slow GPU.

| Level | GTAO | MSAA | Pixel-ratio cap | How reached |
|---|---|---|---|---|
| 3 (default) | on, blend 0.62 | 4× | 1.5 | default |
| 2 | on | 2× | 1.25 | `?q=mid` or auto step-down |
| 1 | off | none | 1.0 | `?q=lo` or auto step-down |

Sources: [cell3d.js](src/cell3d.js#L269-L290), [cell3d.js](src/cell3d.js#L18-L19)

A separate `?px=0.4` parameter renders at a fraction of screen resolution — explicitly provided for the browser test suite running on software GL drivers. Once idle, the scene also participates in the app's on-demand rendering: `tick()` builds a signature string from camera position, open/cut amounts, layer opacities, cell size and dot state, and skips the render entirely when nothing changed and no wake frames remain (the full lazy-mount strategy is covered in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes)).

Sources: [cell3d.js](src/cell3d.js#L18-L19), [cell3d.js](src/cell3d.js#L958-L961), [cell3d.js](src/cell3d.js#L1095-L1100)

## Interaction Surfaces: Pins, Pokes, Compare

Annotations are DOM, not sprites: `makePin` creates absolutely-positioned elements inside a `pinsEl` container that the scene updates against projected 3D anchors every frame (`updatePins`), with callout slots computed in the coordinate frame of `frameRect()` — the square the design mock measured its callouts in. Four built-in pins (Markers, Nucleus cut open, Mitochondria, DNA) each declare which views they appear in; gene callouts additionally draw SVG leader lines from a box beside the cell into the nucleus. The DOM strategy is what keeps the scene compatible with the framework-free UI layer described in [Framework-Free UI Architecture](10-framework-free-ui-architecture).

Sources: [cell3d.js](src/cell3d.js#L594-L610), [cell3d.js](src/cell3d.js#L630-L647), [cell3d.js](src/cell3d.js#L1130-L1149)

Two theatrical systems complete the scene. The **poke** (`drug`, `cytokine`, `clinical`) animates 44 instanced spheres distributing on a Fibonacci sphere: drugs soak in and vanish, cytokines dock and persist, and a clinical result emits two expanding opacity-faded waves from a shell mesh. **Compare mode** clones the entire cell group as a twin ("before" control on the left, annotated cell on the right), pairs every node by traversal order for state sync, hides the tour markers on the control, and links drag rotation across both — one render draws both cells. Note that the clone carries no gene dots; the twin is kept clean by design.

Sources: [cell3d.js](src/cell3d.js#L538-L586), [cell3d.js](src/cell3d.js#L776-L799)

## Working With the Scene: Practical Reference

For developers integrating or testing against the scene, the essential handles are: quality and resolution are URL-driven (`?px=`, `?q=lo|mid`), so tests can force a cheap configuration without touching code; part identity flows through `userData.part` (values: `membrane`, `marker`, `mito`, `er`, `golgi`, `lyso`, `nucleus`, `dna`), which is what both raycast picking and highlight targeting read; and any new organelle must go through `register()` to inherit clipping and fading — a raw material added outside this system will ignore the cut-away and view fades. Deterministic seeding (`rng(seed)` in every builder) means visual regression tests can compare screenshots across runs.

Sources: [cell3d.js](src/cell3d.js#L18-L19), [cell3d.js](src/cell3d.js#L292-L305), [organelles.js](src/organelles.js#L9)

| Integration concern | Where it lives | Key API |
|---|---|---|
| Cheap rendering for tests | `cell3d.js` URL params | `?px=0.4`, `?q=lo` |
| Picking / highlighting a part | `register` + `pick` tags | `userData.part` |
| Adding whole-cell geometry | `cellmodel.js` builders | `meshSDF`, `field2D`, seeded `rng` |
| Adding a dissected close-up | `detail3d.js` | `add(id, group, pins, cuttable)` |
| Coloring anything | `palette.js` | `P.accent`, `P.mito`, … |

Sources: [cell3d.js](src/cell3d.js#L269-L272), [cellmodel.js](src/cellmodel.js#L6-L10), [detail3d.js](src/detail3d.js#L19), [palette.js](src/palette.js#L4-L15)

## Where to Go Next

The organelle surfaces are produced by raymarched fields — the marching cubes extraction, arc-distance primitives and smooth-union operators are dissected in [SDF Geometry Engine](7-sdf-geometry-engine). How the 64 chromatin strands become positioned, colored gene beads is the subject of [Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping). The way pins and cards are orchestrated without a UI framework is covered in [Framework-Free UI Architecture](10-framework-free-ui-architecture), and how scenes mount only when scrolled into view — plus the idle signature check referenced above — is detailed in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes). For the surrounding system, start from [Architecture Overview](5-architecture-overview).
