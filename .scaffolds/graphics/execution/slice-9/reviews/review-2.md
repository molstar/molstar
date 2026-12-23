# Review 2: the revision of drafts/lod-ladder.md

Scope: the revision's diff (the draft, the plan's Gate 0 and Done-when), checked against `_spec/levels-of-detail.md`,
`_spec/particle-store.md`, `_spec/sphere-raster.md`, the survey and the code under `packages/graphics/src/`. Numbers
recomputed (Node): the chain's scales 1, 2.1544, 5.5048, 20.153; `o` 1, 1, 1.1860, 2.0153; `q = √5.505 = 2.34627`;
boundaries 3.40, 7.98, 18.72, 43.92, 103.0, 241.8, 567.2 over `D`; the strides table's `s` and `s^d / k` for d = 3,
2.5, 2 hold (d = 1: item 8); the member row (4 words), the map's 32 bits, the 4-bit stage index (15 the empty one,
at most 15 stages) and the template's three bits (0 the template, 1–7 its samples, `paged-cull.ts:69-77`) hold; Q12's
"about 13×" is `q³ = 12.9`.

1. **major — §6 and §1, the anchor.** Problem: the anchor is "the one sphere a copy once FAR is in", and it draws
   everything while stages are made again (`setPaused`). Every props or data update then turns every near copy into
   one ball the size of the target, the very "blob" the stand-in flag exists to avoid; the flag cannot help, since under
   `setPaused` no finer stage counts as made. For a sheet (`4–7 → one sphere`) the anchor is one ball over a membrane,
   whose error by the draft's own rule (a sphere's Hausdorff distance to the shape) is half the sheet: the map example
   and the error rule disagree. Two more holes: "only within the near region" has no meaning in the store, where a
   finer stage is of every copy (`particle-store.md` §2, "no near copies"; survey §3: the near region is not in the
   store); and nothing says what draws when the coarser stage may not stand in and no finer stage is made (first
   load): the anchor anyway, or nothing (a hole, against `levels-of-detail.md` §1). Evidence: draft §1 "The anchor",
   §6 third item; spec §1 "While the levels are made again the coarsest draws everything". Suggested change: make the
   anchor a member's coarsest **shape-keeping** stage (its coarsest stride, surface or mesh level, as the spec's
   coarsest today), and the one sphere an ordinary far stage made by wants like any other; state that the anchor draws
   whatever its flag where nothing finer is made; drop "within the near region" for the store or say what region it
   means there. The draft holds under either answer to Q5 only after this, since both answers fall back to the anchor.

2. **major — §7, off the store: a copy missing at the widest view.** Problem: "an object's levels are its members'
   first four distinct stages, their ranges the union of the levels mapped to each". A compact member's fifth stage
   (one sphere, levels 5–7) is in none of the four, so no range covers levels 5–7 and the copy draws at no level past
   103/`D`. Second: off the store the ranges are an object's (`uLevels`, `lodMin`/`lodMax`; `getMergeKey` compares
   them, `lod-levels.ts` `getLodLevelsValue`'s comment), while maps are a member's: a d = 2.5 member starts its third
   stride at level 4 (ε = 19.13 > 18.72), a compact one at level 3, so their ranges differ and the draft does not say
   whether they merge. Evidence: draft §7; `renderable.ts:1066-1105` (`aSegmentLod` holds scales, not ranges).
   Suggested change: the map clamped to the fourth stage off the store (every level from the fourth stage's first on
   draws it, the last range open); ranges in the merge key, members of other ranges another object (or ranges from
   the compact chain for every member, the strides alone by `d`).

3. **major — §5, the draw side of the stage table is not specified.** Problem: the draft says where a copy goes (a
   region a stage row) and that "a region's draw record reads" the index ranges, but not how an object draws its
   regions or how the vertex stage finds its stage. Today the draws are a multi-draw list a level (records laid out by
   level blocks × segments, `merged-paged-culler.ts:593-664`), and the vertex stage reads its member's scale and
   stride by the draw's level from a vec4 (`segmentLod(in)[clamp(uDraw.uLodLevel, 0, 3)]`,
   `varyings.wgsl.ts:71,111,177`, `segment.wgsl.ts:47`, GLSL `assign-quad-position-group.glsl.ts:37`). The stage row
   also lacks the stride a sphere stage needs (`vertexId * stride`, `varyings.wgsl.ts:71`): "first and count" do not
   give it. A lane must invent the list count, the uniform and the lookup. Suggested change: say "a draw list a stage
   index (at most 15) an object, `uLodLevel` the index; the vertex stage reads the row at its member's first plus the
   index (scale, stride, first)"; add the stride as the row's eighth word (seven used, 32 B holds it); the raster's
   per-instance level (`sphere-raster.wgsl.ts:497-506`, `MaxSphereRasterLevels`) the same lookup.

4. **major — §6, where the signed fade lives.** Problem: "written by the cull into both stages' regions with a signed
   fade a draw-record entry". A region's entries are pose slots (`indices`, a u32 each, `paged-cull.ts:711`); a draw
   record is indirect arguments. A fade an entry needs a home: bits of the slot word (a bound on slots the draft does
   not state) or a second array (beside an index buffer that reached hundreds of MiB, `paged-cull.ts:111-116`). The
   choice decides the memory bound and the vertex stage's read. Suggested change: band entries in band regions of their
   own a stage row (rooms grown as now), their fades in a parallel array sized by those rooms alone, so memory follows
   the band's share as §6 claims; or the slot word's high bits with the slot bound stated.

5. **major — plan's Done-when, STRIDES: the coverage test cannot fail.** Problem: with `s = o · k^(1/d)`,
   `s^d / k = o^d`, and every `o ≥ 1` by construction; the test checks the formula, not holes. Holes come from what it
   ignores: kept items every k-th in order (not spread evenly over the sheet) and the spheres' overlap. Evidence: draft
   §3 "Coverage `s^d / k = o^d ≥ 1`"; plan Done-when STRIDES. Suggested change: a coverage test of what is drawn: the
   share of a sheet's level-0 projected footprint covered by its spheres at levels 1–3 (projected discs on a CPU grid,
   quick), on a lattice sheet and a disordered one, against a bound (for example 99 %); the `s^d / k` identity a unit
   test of the formula only.

6. **major — Defaults, "nothing else moved" is not so.** Problem: a stage starts at the first ladder boundary past its
   error (§3), so every mesh, tube and surface level in the store, and off it by §7 on WebGL too, starts up to `q =
   2.35×` further than its own boundary does now (more triangles at every distance); surface grids are 2× apart, under
   `q`, so a grid can share a band with the next and never be drawn; template copies leave their halvings (Q4); and
   compact strides equal today's at size factor 1 only (item 10). Evidence: §3 "up to `q` later"; Tensions "A stage's
   start rounded to a boundary"; `mesh-levels.ts:34-43`, `surface-levels.ts:82-91`. Suggested change: Defaults lists
   these changes; LADDER's Done-when adds frame time and primitives by kind against the parent on the camera path, not
   only the popping metric.

7. **minor — §5, what occludes and what is occluded.** "The drawn stage's occluder grid" does not exist: a grid is one
   an object's state, of the particles' densities (`occluder-grid.ts:16-41`, `frame-render.ts:243-256`). And the
   occludee's test still uses the invariant radius (`occluded(vec4<f32>(p, radius))`, `paged-cull.wgsl.ts`, the
   `instance` function), missing from "the corrected reach" list: a stride-1000 copy (spheres 20× an atom) hidden by its
   invariant sphere but not by its spheres is culled. Change: "the object's grid or the last frame's depth, as now";
   add the Hi-Z test to the list the corrected reach is read by.

8. **minor — §3 table, d = 1.** By the code's nesting (`getNestedStrides`: the adjusted stride rounded first, then to a
   multiple, `lod-levels.ts:131-148`), `round(10^(2/3)) = 5`, `round(5/2) · 2 = 6`: strides 2, 6, 12 (s 7.12), not 2,
   4, 12. The other rows agree either way. State the rounding order or fix the row.

9. **minor — §2, stride 1000's start rests on an equality.** ε₃ = 2 r₀ s₂ = 18.716 and `y₀ q²` = 18.716 when `q` is
   taken from `s₂`: `ε ≤ T · y_j` then holds or fails by rounding, and stride 1000 moves to level 4 when it fails. With
   the literal 5.505 the margin is 4·10⁻⁵. Define `q` from the literal and compare with a relative tolerance. Also the
   last boundary is 567, not 568.

10. **minor — §3, "Compact is today's chain exactly".** At size factor 1 only: today a stride is adjusted by
    `sizeFactor^bias` (2.7, 2.3) and scaled by `stride^(1/bias)` (`lod-levels.ts:111-128`), the draft by `sizeFactor^d`
    and `o · k^(1/d)`; at size factor 2 stride 100 becomes 15 today, 13 here. Say "at size factor 1".

11. **minor — §1, §3, §5: `o` and the one sphere past the chain.** `o` is given for four stages; the one-sphere stage
    of a particle target (levels 5–7, and the anchor today) and a template's stride stages past the third (up to seven)
    have no `o`, and a particle target's one sphere has no rule for its centre and radius (the sphere tree's
    "projected area" is for meshes). Give the rule (the one sphere matched by projected area, `o` held at the last
    value past the chain).

12. **minor — §4, markers and picks.** The store marks one group an instance and picks by slot already
    (`particle-store.md` §4; `paged.ts:1505-1517`): a far copy's marker is its own store index, no count a copy is
    needed, and "no pick by group at that distance" is no change in the store. Drop both.

13. **minor — §6, the band.** "The last tenth of a level's width in log distance, as `fade` now": today's band is a
    share of the boundary's distance (`varyings.wgsl.ts:150-152`); a tenth of `ln q` is 8.2 %. Pick one. And the band
    should compare the stages after the fallback: two mapped stages that resolve to one made stage are written twice.

14. **minor — Q3, not revised, now contradicts §3.** "A stride its own stage where its count differs by about 8× from
    the next" would merge the new strides for d < 3 (2, 6, 12; 5, 20, 100 differ 2–5×). Restate Q3 as "by error
    alone" or drop it.

15. **minor — Q12's recommendation against the Intent and §5.** A per-level multiplier "applied continuously" changes a
    sphere's size inside a stage, which the Intent ("no change of size inside a stage") rules out as written; and the
    stage row's corrected reach and largest sphere are constants, so they must take the multiplier's largest over the
    stage. Reword the Intent ("no step of size inside a stage") and say so in §5.

16. **minor — plan, MAP's budget.** The cull's time is compared at four and eight levels, but the cost now follows the
    draw lists a stage index (up to 15 an object, item 3) and the band's records, which come at FADES, after MAP.
    Measure at the stage count a scene of several kinds has, and the band's share at FADES.

The Gate 0 questions the revision added or changed: Q4, Q10, Q11 and Q13 are real choices, stated fairly, each with a
recommendation and an alternative, and the draft holds under either answer (Q10's alternative after item 2 only
matters for the recommended answer). Q5 is a real choice and fairly stated, but neither answer holds until item 1 is
fixed. Q12 is a real choice; its recommendation needs item 15's wording.

**Verdict**: not ready as is. Ready for Gate 0 after items 1–6 (the anchor, the off-store ranges, the draw side of
the stage table, the fade's storage, a coverage test that can fail, and true Defaults); the minors can be folded in at
the same pass or carried as lane notes.
