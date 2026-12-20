

Every soft, hand-sculpted surface in OpenCell's 3D cell — the folded rough ER ribbons, the swollen Golgi cisternae, the cut-open mitochondrion, the quartered nucleus — begins life as a **signed distance function (SDF)**: a scalar function `f(x, y, z)` that returns the distance to a surface, negative inside and positive outside. This page documents the two-layer geometry engine that turns those mathematical fields into renderable triangle meshes: the primitive operators and surface-nets mesher in `src/sdf.js`, and the cell-specific field-composition recipes in `src/cellmodel.js`. Scene assembly, cameras, and lighting live one level up and are covered in [3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles).

The engine's stated philosophy is sculptural, not procedural-mesh tinkering: shapes are blended with smooth unions, hollowed, and cut open, then converted to a triangle mesh with **surface nets** — the way a sculptor or a Blender artist blocks out soft clay forms ([sdf.js](src/sdf.js#L1-L3)).

## Why Implicit Solids Instead of Parametric Meshes

The repository contains two geometry systems, and understanding why the app scene chose SDFs clarifies the whole frontend. The parametric system in `src/organelles.js` builds surfaces directly — a `slab()` helper skins a `fn(u, v) → Vector3` surface into a thick sheet with shared edge vertices, and stacks/tubes are assembled from lathe and tube primitives ([organelles.js](src/organelles.js#L1-L9), [organelles.js](src/organelles.js#L15-L48)). Parametric surfaces are fast and predictable, but combining them (a hollow shell with a sliced-open face, a fold blending smoothly into a floor) requires manual vertex surgery.

The SDF path inverts this: shape logic is expressed as **arithmetic on distance fields**, where boolean operations are `max` (intersection), `min` (union), and their smooth blends. A mitochondrion cut open lengthwise is one expression — hollow a capsule, intersect with a half-space, smooth the rim. The field is then sampled and meshed *once* at scene construction, producing ordinary static `THREE.BufferGeometry` objects that downstream code treats like any other mesh. This gives three properties the design renders demand:

1. **CSG without seams** — hollowing, cutting, and blending are single `max`/`smin` expressions, so cut faces meet walls with rounded lips rather than z-fighting patches.
2. **Analytic normals** — vertex normals come from the field's gradient, so shading is smooth "like a subdivided sculpt" with no UV-dependent artifacts ([sdf.js](src/sdf.js#L43-L44)).
3. **One honest solid** — the open nucleus is a single mesh whose outer skin, cut faces, and inner wall are distinguished by vertex colours rather than separate aligned meshes ([cellmodel.js](src/cellmodel.js#L196-L198)).

```mermaid
graph TD
    subgraph FieldLayer["Field composition (cellmodel.js)"]
        A["arc2 / capsule / seg2<br/>distance primitives"] --> B["CSG recipes<br/>smin · smax · extrude"]
        C["field2D cache<br/>bilinear 2D sampling"] --> B
        B --> D["f(x,y,z) → signed distance"]
    end
    subgraph MeshLayer["Meshing (sdf.js)"]
        D --> E["meshSDF: surface nets"]
        E --> F["THREE.BufferGeometry<br/>position · gradient normals<br/>optional vertex colours"]
    end
    subgraph SceneLayer["Scenes"]
        F --> G["cell3d.js — whole cell<br/>(app + landing hero)"]
        F --> H["detail3d.js — focus views<br/>mito / ER / Golgi"]
        F --> I["clay.js materials<br/>clay grain · glass skin"]
    end
```

The landing hero mounts exactly the same `CellScene` through a lazy proxy, so hero and app share one geometry pipeline ([scene-lazy.js](src/scene-lazy.js#L3-L21), [hero3d.js](src/hero3d.js#L5-L37)).

Sources: [sdf.js](src/sdf.js#L1-L3), [organelles.js](src/organelles.js#L1-L9), [cellmodel.js](src/cellmodel.js#L196-L198), [scene-lazy.js](src/scene-lazy.js#L3-L21), [hero3d.js](src/hero3d.js#L5-L37)

## The Operator Library (`src/sdf.js`)

The engine's entire primitive layer is eight exports, split into blending algebra and distance evaluators. The blending pair is the classical polynomial smooth-minimum: `smin(a, b, k)` interpolates between `a` and `b` over a transition width `k`, subtracting the parabolic term `k·h·(1-h)` that rounds the union seam ([sdf.js](src/sdf.js#L6-L8)). `smax` is defined by De Morgan duality, `-smin(-a, -b, k)`, giving smooth intersection and subtraction for free ([sdf.js](src/sdf.js#L8)). A tighter blend constant `k` means a crisper edge; the cell models use `k` values around `0.012` — roughly a hundredth of the unit cell radius — which is what produces the soft-but-readable rims on cut faces.

| Operator | Signature | Role in the cell models |
|---|---|---|
| `smin` | `(a, b, k)` | Smooth union — e.g. mitochondrial crista fold blending into the matrix floor |
| `smax` | `(a, b, k)` | Smooth intersection/cut — hollow shells sliced by half-spaces |
| `seg2` | `(px, py, ax, ay, bx, by)` | 2D point-to-segment distance, projection clamped to the segment |
| `extrude` | `(d2, y, y0, y1, r)` | Pushes a 2D field into a vertical slab between `y0`–`y1` with rim rounded by `r` |
| `arc2` | `(x, z, cx, cz, r0, a0, a1, amp, k, ph)` | Distance to a wavy arc in the xz-plane; returns `{d, t, phi}` |
| `capsule` | `(p, a, b, r)` | 3D round-capped segment — the mitochondrion body |

Two operators carry most of the organelle character. `extrude` is a rounded-box bound: with `wx = d2 + r` and `wy = |y - mid| - halfHeight + r`, it evaluates `min(max(wx, wy), 0) + hypot(max(wx, 0), max(wy, 0)) - r`, so any 2D distance field becomes a wall whose top rim, base, and vertical edges are all filleted by `r` ([sdf.js](src/sdf.js#L16-L20)). Because the top bound is a parameter, cellmodel passes a *varying* top height per (x, z) — walls that rise and fall like the design renders. `arc2` is the ER/Golgi workhorse: it measures the radial gap `|ρ - r(φ)|` to an arc whose radius is modulated as `r(φ) = r0 + amp·sin(k·φ + ph)`, and crucially divides that gap by `sqrt(1 + (dr/ρ)²)` — a slope correction that keeps the distance near-exact despite the varying radius ([sdf.js](src/sdf.js#L21-L36)). Past the arc's angular ends it falls back to the distance to the endpoint. The returned `t` parameter (position along the arc) is not just metadata: `golgiGeometry` uses it to swell the cisterna rims, multiplying wall thickness by `1 + 0.65·|2t - 1|⁶` ([cellmodel.js](src/cellmodel.js#L141-L149)).

Sources: [sdf.js](src/sdf.js#L6-L8), [sdf.js](src/sdf.js#L11-L20), [sdf.js](src/sdf.js#L21-L41), [cellmodel.js](src/cellmodel.js#L141-L149)

## `meshSDF`: Surface Nets Meshing

`meshSDF(f, min, max, step)` is the bridge from continuous fields to GPU buffers. It implements **surface nets** rather than marching cubes: instead of a 256-case lookup table producing vertices on edges, every grid cell the surface passes through emits exactly *one* vertex, positioned at the average of the zero crossings along that cell's crossed edges, and quads are emitted per crossed grid edge ([sdf.js](src/sdf.js#L43-L44)). The result is a topologically consistent, watertight mesh with far fewer vertices than marching-cubes output at equal smoothness — appropriate here, since these meshes are built once and rendered many times.

```mermaid
flowchart TD
    S["Sample f on the lattice<br/>nx·ny·nz Float32Array"] --> M["Per cell: 8-corner sign mask<br/>(skip if mask = 0 or 255)"]
    M --> X["For each of 12 cube edges with a sign change:<br/>linear zero crossing t = va/(va−vb)"]
    X --> V["One vertex per cell:<br/>mean of crossing points"]
    V --> Q["Three axis passes over grid edges:<br/>emit one quad per crossed edge<br/>(quad dropped if any neighbour cell is unmeshed)"]
    Q --> N["Normals: central-difference gradient<br/>of f at each vertex, h = step/2"]
    N --> W["Winding repair: flip triangle if its<br/>face normal opposes summed vertex normals"]
    W --> G["THREE.BufferGeometry:<br/>position + normal + index<br/>(Uint16 ≤ 65 535 verts, else Uint32)"]
```

Several implementation choices deserve attention. The 12 cube edges are generated programmatically from bit combinations — for each corner `c` and each bit `b ∈ {1, 2, 4}` not yet set, edge `(c, c | b)` — avoiding any hardcoded edge table ([sdf.js](src/sdf.js#L53-L54)). Quad orientation is decided by the sign at the lower corner of the crossed edge, and a post-pass recomputes the cross-product face normal of every triangle and swaps two indices if it opposes the summed vertex normals — a cheap guarantee that face winding agrees with the field's inside/outside direction ([sdf.js](src/sdf.js#L72), [sdf.js](src/sdf.js#L91-L98)). The quad passes deliberately start at index 1 on their two perpendicular axes, leaving a one-cell border unmeshed; the `quad()` guard discards any quad touching an unmeshed (`-1`) cell, which is safe because every field extends well beyond its surface inside the requested bounds ([sdf.js](src/sdf.js#L73-L84)). Finally, index width is chosen at assembly time: meshes with more than 65 535 vertices get a `Uint32BufferAttribute`, everything else stays on the cheaper `Uint16` path ([sdf.js](src/sdf.js#L102)).

> [!TIP]
> Normals are computed by re-evaluating the *field* (six extra `f` calls per vertex), not by accumulating face normals. This is why the mesher's output shades like a sculpt even at coarse steps — and why the cheap cached fields described below matter as much for normal computation as for the initial sampling.

Sources: [sdf.js](src/sdf.js#L43-L58), [sdf.js](src/sdf.js#L53-L54), [sdf.js](src/sdf.js#L72-L84), [sdf.js](src/sdf.js#L85-L98), [sdf.js](src/sdf.js#L99-L105)

## Field-Composition Recipes (`src/cellmodel.js`)

`cellmodel.js` is the sculptor's studio: a set of builders, each returning `{geometry, placement data}` pairs in a unit-sphere layout (`LAYOUT` fixes the membrane radius, wall thickness, cytoplasm floor, nucleus centre, and the two mitochondrion poses) ([cellmodel.js](src/cellmodel.js#L12-L19)). Three reusable recipes cover every SDF-meshed organelle.

**Recipe 1 — cached 2D field + variable-height extrusion** (rough ER, Golgi, ER close-up patch). All three organelles are "vertical walls whose footprint is a set of wavy arcs." The 2D distance to the nearest arc is computed analytically with `arc2`, but instead of re-evaluating it per 3D sample, the builder wraps it in `field2D` — a grid sampled *once* at half-step resolution over the (x, z) extent, later read with bilinear interpolation of both the distance and the local top height ([cellmodel.js](src/cellmodel.js#L70-L80)). The comment states the insight directly: walls are vertical, so the expensive part of the distance depends only on x and z. The 3D field is then just `extrude(d2, y, F - 0.1, tp, round)` — the bottom sits below the cytoplasm floor so the walls appear to grow out of it, and the top `tp` rises and falls with the arc's phase ([cellmodel.js](src/cellmodel.js#L101-L104)). A companion detail: ribosome beads are *not* sampled from the meshed surface; they are placed using the same analytic arc parameters (`rad + amp·sin(k·φ + ph)`), with a probability split between the ribbon top and its sides ([cellmodel.js](src/cellmodel.js#L107-L116)).

**Recipe 2 — capsule CSG** (mitochondrion). The body is a capsule squashed vertically by evaluating it at `y/sq` and scaling the result back by `sq` — a coordinate trick that preserves the field's distance property under the squash ([cellmodel.js](src/cellmodel.js#L166-L172)). The green shell is a hollow, sliced solid in one expression: `smax(max(outer, −inner), y − cut, 0.012)` — smooth-intersect the hollowed capsule with a half-space that cuts it open lengthwise ([cellmodel.js](src/cellmodel.js#L167-L171)). The cream interior is built separately: a matrix floor clamped inside the inner wall, blended via `smin` with one meandering crista fold whose own footprint is a sine wave distance passed through `extrude` ([cellmodel.js](src/cellmodel.js#L173-L181)). Shell and interior are meshed independently at step `0.0058`, giving the focus view two meshes it can colour differently ([detail3d.js](src/detail3d.js#L22-L34)).

**Recipe 3 — sphere shell + plane cuts + vertex-colour classification** (open nucleus). The shell is the pure arithmetic hollow sphere `max(l − r, ri − l)`; the front-left quarter is removed by smoothly intersecting with two half-space planes, `smax(shell, min(x·a1x + z·a1z, x·a2x + z·a2z), 0.012)` ([cellmodel.js](src/cellmodel.js#L199-L204)). Because the result is one mesh, the three material regions — outer skin, cut faces, inner wall — are encoded as vertex colours after meshing, classified geometrically: a vertex is on the cut face when it lies within `0.006` of either cutting plane and strictly between the two shell radii; otherwise inner vs. outer is decided by which side of the mean shell radius it falls ([cellmodel.js](src/cellmodel.js#L205-L214)).

> [!TIP]
> The `field2D` cache is the engine's single biggest performance lever: it samples each organelle's 2D footprint at *half* the meshing step, so per-sample cost drops from "loop over every arc" to two bilinear lerps — and the mesher's six gradient evaluations per vertex hit the same cache.

Sources: [cellmodel.js](src/cellmodel.js#L12-L19), [cellmodel.js](src/cellmodel.js#L70-L80), [cellmodel.js](src/cellmodel.js#L83-L123), [cellmodel.js](src/cellmodel.js#L135-L162), [cellmodel.js](src/cellmodel.js#L165-L184), [cellmodel.js](src/cellmodel.js#L198-L216), [cellmodel.js](src/cellmodel.js#L219-L243), [detail3d.js](src/detail3d.js#L22-L34)

## Builder Reference

Not every shape in `cellmodel.js` is SDF-meshed. Rotational bodies — the glass membrane bowl and lid with their round cut lip, the nucleus envelope, the smooth-ER tubes — are `THREE.LatheGeometry` profiles (with an irregular `wobbleR` displacement breaking the perfect sphere), and chromosomes are `CatmullRomCurve3` strands swept into tubes along golden-angle-spread territories ([cellmodel.js](src/cellmodel.js#L35-L52), [cellmodel.js](src/cellmodel.js#L264-L284)). The table below separates the two families and records each SDF mesh's sampling budget, all verifiable from the builder bounds.

| Part | Builder | Technique | Field recipe | `step` | Lattice (approx.) |
|---|---|---|---|---|---|
| Rough ER walls | `erGeometry` | SDF | 4 ring arcs via `arc2` → `field2D` → `extrude` | 0.012 | ≈ 128 × 23 × 128 |
| Golgi walls | `golgiGeometry` | SDF | 4 cisternae arcs, swollen ends → `field2D` → `extrude` | 0.0095 | ≈ 81 × 29 × 84 |
| Mito shell + matrix | `mitoGeometry` | SDF | squashed capsule CSG, analytic | 0.0058 | ≈ 105 × 36 × 46 |
| Open nucleus | `nucleusOpenGeometry` | SDF | hollow shell + 2 plane cuts, analytic | 0.0055 | ≈ 132³ |
| ER close-up patch | `erPatchGeometry` | SDF | 5 sine-wave rows, rounded ends → `field2D` → `extrude` | 0.0135 | ≈ 142 × 45 × 93 |
| Membrane bowl/lid/fill | `membraneGeometry` | Lathe + wobble | rotational profile + round lip | — | — |
| Nucleus envelope, nucleolus | `nucleusGeometry` | Sphere primitives | — | — | — |
| Nucleus bowl (gene view) | `nucleusBowlGeometry` | Lathe + vertex colours | rotational profile | — | — |
| Chromosomes | `chromosomeStrands` | Tube sweep | random-walk curves, territory constraints | — | — |
| Smooth ER tubes | `tubeGeometry` | Lathe | open tube with rounded lip | — | — |

Sources: [cellmodel.js](src/cellmodel.js#L35-L52), [cellmodel.js](src/cellmodel.js#L101-L104), [cellmodel.js](src/cellmodel.js#L151-L153), [cellmodel.js](src/cellmodel.js#L182-L183), [cellmodel.js](src/cellmodel.js#L204), [cellmodel.js](src/cellmodel.js#L234-L236), [cellmodel.js](src/cellmodel.js#L264-L284)

## From Field to Pixels

The meshed geometries are consumed by two scene builders, and both wrap them in the same material language defined in `src/clay.js`. The `clay()` material perturbs `MeshPhysicalMaterial` normals with a procedural object-space height field — layered value noise for fine grain and soft lumps, plus optional round pits — converted to a normal change via screen-space derivatives, the same trick three.js uses for bump maps, so it needs no textures or UVs ([clay.js](src/clay.js#L1-L3), [clay.js](src/clay.js#L30-L50)). This is where the SDF engine's gradient normals pay off a second time: the screen-space derivative of the noise height field is only stable on top of geometrically smooth normals, which is exactly what surface nets produce. A silhouette fade (`smoothstep` on the view-angle dot product) suppresses the derivative blow-up at grazing angles ([clay.js](src/clay.js#L43-L46)). Companions include `glassSkin` with a Fresnel edge band for the membrane ([clay.js](src/clay.js#L54-L75)) and `frosted` transmission for the cytoplasm fill ([clay.js](src/clay.js#L87-L92)).

`CellScene` consumes the whole set: `membraneGeometry` shells the cell, `erGeometry`/`golgiGeometry`/`mitoGeometry` populate the cytoplasm, and the open-nucleus mesh anchors gene dots ([cell3d.js](src/cell3d.js#L16), [cell3d.js](src/cell3d.js#L355-L358)). The dissection close-ups (`detail3d.js`) reuse the *same* builders — `mitoGeometry`, `erPatchGeometry`, `golgiGeometry` — rescaled and relabelled, so the focus view and the whole cell agree on every contour ([detail3d.js](src/detail3d.js#L5), [detail3d.js](src/detail3d.js#L22-L60)). Rendering applies **GTAO ambient occlusion** rather than real-time shadow maps (explicitly disabled as too costly, with AO "darkening the folds and crevices" instead) at 0.62 blend intensity and a 0.6-resolution AO buffer, with three auto-degrading quality levels ([cell3d.js](src/cell3d.js#L146-L148), [cell3d.js](src/cell3d.js#L222-L245), [cell3d.js](src/cell3d.js#L273-L290)). The interactive cut-away is *not* part of the geometry engine at all — it is three clip planes slicing an octant at render time, applied to every registered material ([cell3d.js](src/cell3d.js#L189-L190), [cell3d.js](src/cell3d.js#L292-L304)), which is why the same SDF meshes serve both the whole and cut views.

Sources: [clay.js](src/clay.js#L1-L27), [clay.js](src/clay.js#L30-L50), [clay.js](src/clay.js#L54-L92), [cell3d.js](src/cell3d.js#L16), [cell3d.js](src/cell3d.js#L146-L148), [cell3d.js](src/cell3d.js#L189-L190), [cell3d.js](src/cell3d.js#L222-L245), [cell3d.js](src/cell3d.js#L273-L290), [cell3d.js](src/cell3d.js#L292-L304), [cell3d.js](src/cell3d.js#L355-L358), [detail3d.js](src/detail3d.js#L5), [detail3d.js](src/detail3d.js#L22-L60)

## Performance Characteristics

The engine's cost model is simple: everything is paid **once at scene construction**, never per frame. Three levers control build cost and quality.

| Lever | Mechanism | Evidence |
|---|---|---|
| Field caching | 2D footprints sampled once at half-step, read bilinearly; applies to both value and gradient passes | [cellmodel.js](src/cellmodel.js#L70-L80) |
| Step size per part | Finer steps only where curvature demands it (mito 0.0058, nucleus 0.0055; broad ER walls 0.012–0.0135) | builders table above |
| Index width | `Uint16` until 65 535 vertices, `Uint32` beyond — keeps typical organelle meshes on the narrow path | [sdf.js](src/sdf.js#L102) |
| Border skipping | Quad passes leave a one-cell border; boundary-touching quads are dropped | [sdf.js](src/sdf.js#L73-L84) |

The analytic fields are Lipschitz-safe by construction — `arc2` normalizes by the radius slope, `capsule` is exact, and the mito squash rescales the field — so the surface-nets vertex averaging and central-difference gradients behave consistently across all five builders. Because meshing happens synchronously during `CellScene` construction, the landing hero deliberately defers scene creation until the page is idle or the visitor interacts, behind the poster image ([hero3d.js](src/hero3d.js#L43-L50)) — the geometry engine is the reason that "the cell takes a moment of work to build" comment exists. Runtime rendering cost is governed instead by the on-demand render loop and quality ladder described in [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes).

Sources: [cellmodel.js](src/cellmodel.js#L70-L80), [sdf.js](src/sdf.js#L73-L84), [sdf.js](src/sdf.js#L102), [hero3d.js](src/hero3d.js#L43-L50)

## Key Takeaways

The SDF geometry engine is a compact, dependency-light design: one 106-line module (`sdf.js`) supplies smooth-boolean algebra, four distance primitives, and a table-free surface-nets mesher that emits standard three.js buffers; one modelling module (`cellmodel.js`) expresses each organelle as a composition recipe over those primitives. The meshed results are static, vertex-coloured, gradient-shaded geometries that the app scene, the hero scene, and the dissection close-ups all share. Two design decisions ripple through everything downstream: normals derived from the field gradient (which make the procedural clay grain possible), and build-once meshing (which keeps the render loop free of geometry work).

To continue through the visualization stack:

- **[3D Cell Scene & Organelles](8-3d-cell-scene-and-organelles)** — how these meshes are assembled, lit, and animated inside `CellScene`
- **[Gene Dots & Chromosome Mapping](9-gene-dots-and-chromosome-mapping)** — how gene beads attach to the SDF-meshed organelles and chromosome curves
- **[On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes)** — how the build-once geometry is rendered only when needed