# Review 1: drafts/lod-ladder.md

Paths under `packages/graphics/src/` unless named otherwise.

1. **Blocker. §2 The ladder by a rule; Defaults; Done-when LADDER.** The geometric ladder cannot reproduce
   `LodPixelChain`'s boundaries, and the sphere stride's error is not defined, so "compact keeps 10, 100, 1000" and
   "images unchanged" can be neither met nor checked.
   - Evidence: the chain's boundaries are `2·1.7·stride^(1/bias)/D` = 3.4, 7.3, 18.7 over `D`, ratios 2.15 and 2.55
     (`geo/geometry/lod-levels.ts:88-90`, `:154-159`); `q = 2` gives 3.4, 6.8, 13.6. So stride 100 would start 27 %
     nearer. The level's indexing is also unclear. `j = floor(log_q(d / y₀))` makes level 0 the band `[y₀, 2y₀)`, but
     the chain's level 0 is `[0, 3.4/D)`. Nothing says whether `ε_j` is taken at the band's near end or its far end. With
     `ε_j = D·y_j` at the near end and a stride's error at its own boundary, stride 10 would map to level 2, not level 1.
     §3 names "a sphere stride's [error] from its spacing" but gives no formula.
   - Suggested change: define the band (`[y_j, y_{j+1})`, `j < 0` clamped to 0, the last band open) and say which end
     `ε_j` is read at. Give the stride's error as a formula (for example `ε(k) = 2·r₀·s(k)`, the chain's own boundary
     rule). State the boundaries that change against the chain, as numbers. Turn LADDER's Done-when into "the popping
     metric not above the parent's, and these images looked at", not "images unchanged". If unchanged images are a
     requirement, the ladder needs a per-level table, not a rule.

2. **Blocker. §3 Sphere strides by dimension; Size corrections.** "A stage keeps its stride over the levels it spans;
   its radius scale is the level's" makes spheres change size at every level boundary inside a stage. The draft's own
   Intent rules that out ("no shrink where a level changes"). With `q = 2`, a fixed stride whose radius doubles each
   level covers 8× more volume each level.
   - Evidence: §3, line 61-62. Today the scale belongs to the stride (`lod-levels.ts:124`, `Math.pow(of, 1/scaleBias)`).
     The worked numbers are also wrong: `k_j = k_compact · s_j^(d-3)` with `s` = 2.15, 5.51, 20.1 gives a sheet 4.6,
     18.2 and 49.6, not "about 5, 20, 40". 40 is the value nesting rounds to, and nesting changes the coverage
     `s^d/k` that STRIDES' Done-when tests.
   - Suggested change: tie the radius scale to the stage, `s = (c·k)^(1/d)`, constant over the levels it spans. A
     stage's own error then decides where it starts. Print the nested strides and their `s^d/k` for `d = 1, 2, 2.5, 3`.

3. **Blocker. §5 Regions and draw records by stage; the member's row.** MAP and EXTRAS need a stage table, and the draft
   gives none.
   - Evidence: the row holds the map, the stage count and the band, in three vec4s. That leaves no place for a stage's
     object, its index range in the member's geometry, its scale or correction, its error or its reach. §3 calls the
     correction "the drawn stage's uniform", but strides depend on each member's `d` and `sizeFactor`
     (`getNestedStrides`, `lod-levels.ts:138-146`), so the value is per member and per stage. A merged member's own
     scale lives in `aSegmentLod` today (`gl/renderable.ts:1104`).
   - Regions today are `member·levelCount + level`. Raster regions are `uRasterBase + level·memberCount + member`, and
     the raster rows are a vec4 per member, indexed `min(level, 3)` (`gl/webgpu/shader/paged-cull.wgsl.ts:541-564`). The
     draft never mentions the raster regions or rows.
   - With per-member stage counts, "regions by stage" needs either prefix offsets or a fixed number of stages per
     member. The plan lists "three vec4s may not hold it" as a risk, yet the draft states "three vec4s, as now" as
     decided.
   - Dropping the level ranges from `getStoreObjectKey` merges meshes with different level ranges into one object. Each
     member's per-stage index range then needs a home, which today is the object's (`getMergeLodKey`).
   - Suggested change: add a layout section with these parts:
     - the row, carrying the map's nibbles and an offset into a stage table;
     - the stage table, one row per member stage: object or kind, first and count in the member's geometry, scale and
       correction, reach, and whether it may stand in;
     - regions as `member·MaxStages + stage`, or by prefix;
     - raster rows and regions by stage;
     - the limits: stages per member, levels, and bytes per member.

4. **Major. §2 A boundary spread by placement.** "Spheres and points only; surfaces and meshes keep their dither"
   contradicts the code and the spec, and gives no replacement for the store.
   - Evidence: the store spreads every member's level, meshes and tubes included (`paged-cull.wgsl.ts:651`,
     `d *= levelSpreadAt(stored)`). `levels-of-detail.md` §1 says the same ("and the page store's levels and splits").
     The store picks one level with no dither (`paged-cull.wgsl.ts:653-658`); only off-store objects dither, in the
     vertex stage (`gl/webgpu/shader/chunks/varyings.wgsl.ts:165-172`). So narrowing the spread before FADES brings back
     the seam the spread removed, for meshes and tubes in the store.
   - The spread is also already built (`gl/renderable.ts:624-644`, `lod.wgsl.ts:30-34`). The draft's "why" describes a
     bug that is fixed, and SPREAD as a lane mostly changes scope.
   - The draft's own §2 argues against narrowing: if the cull decides the level once and every object reads it, one
     factor applies to all kinds at no extra cost.
   - Suggested change: keep the spread on every kind in the cull, with the dither added on top at FADES. Say the spec's
     §1 sentence stays. Restate SPREAD's scope as what is not built yet, or drop the lane.

5. **Major. §6 Fades across kinds against §2 "a level picked once".** "Both objects draw the copy in the band, the shared
   dither on the cull's pick" needs things the draft does not design.
   - The cull has to write a band copy into two regions, with a fade value per entry.
   - Today the fade is computed in the vertex stage from its own distance (`varyings.wgsl.ts:140-175`), which is the
     "object decides a boundary" that §2 forbids.
   - The sphere raster cannot dither: it draws only opaque objects with "no fade by distance" (`sphere-raster.md` §1).
     So a far sphere stage inside a band is either taken off the raster or drawn whole.
   - Draw records grow by the band's share of copies.
   - Suggested change: the cull writes a band copy into both stages' regions with a signed fade per entry in the draw
     record, and the vertex stage reads it and never recomputes it. Raster entries in a band go to the impostors. Give
     the band's width as a share of the ladder step, and put the doubled records into MAP's cull-time budget.

6. **Major. §6 The cheapest made stage draws; Consequences.** The fallback replaces the anchor that
   `levels-of-detail.md` §1–§5 rest on, and the Consequences name one sentence of it.
   - Evidence: "the coarsest is always there… every other rule falls back on it". `setPaused` has the coarsest draw
     everything during an update. The memory "of the finer levels, the coarsest not counted" (§4), and the let-go order
     and "a level is not let go while a finer one… is to be made" (§4) also rest on it, as does
     `LevelsOnDemand.refresh`, coarser-only (`repr/levels-on-demand.ts:165-174`).
   - "Finer or coarser" is unbounded: a scene of thousands of far copies could stand in with atoms, a spike in memory
     and frame time. With no stage made yet, "never by nothing" has nothing to draw.
   - Suggested change: keep one anchor stage per member that is always made, never let go, and made first (the one
     sphere per copy: cheap, and of every kind). A finer stand-in comes after it, only within a budget or the near
     region. List every spec sentence that changes in the In-the-specs table.

7. **Major. §6 Stages made by wants (30 s cooldown, 200 ms fades).** These numbers have no reason, and they clash with
   the code and the specs.
   - Evidence: `LevelsOnDemandTimes.letGoCooldownMs` is 1000 (`repr/levels-on-demand.ts:109`), and spec §4 makes the
     waits tuned module values.
   - A time-based fade in and out is a new mechanism, separate from the distance dither. It breaks the settled image
     (spec §5; REPRO's "one view opened twice settles to the same image") unless settling waits for the fades. It also
     makes the copy ineligible for the raster.
   - Suggested change: drop the time fade, or say that settled means every fade is complete and that `freezeLevels`
     freezes it. Keep the cooldown as a module value, with a measurement behind any change from 1 s.

8. **Major. Scope: the paths outside the page store.** The Intent says "for any data", but the Decision covers only a
   WebGPU slot store.
   - Evidence: WebGL has no store and never will. The CPU's `cullSegment` uses `aSegmentLod` vec4 and
     `uLodLevel = min(j, 3)` (`gl/renderable.ts:1066-1105`). The cell cull's `uLevels` is m4 (`gl/compute/cell-cull.ts:30`,
     `:149`). On WebGPU, flat lists with cartoon or surface targets go off the store too (survey §1; `representation.ts`
     `:693-704`).
   - Off the store, the vertex stage still decides levels (point 5), and WebGL1 has no spread.
   - LADDER says "both cullers", but MAP, EXTRAS and FAR say nothing about them.
   - Suggested change: add a section, "Off the store". The ladder's rule holds there with at most four levels, as the
     member's first four map entries or a merged map. There are no stages across kinds, far spheres come only where the
     raster runs, and there is no spread on WebGL1. Name what a reader sees differ between the paths.

9. **Major. §2 "the same for every target of a store": templates.** Templated copies are a second ladder, and the draft
   leaves them out.
   - Evidence: `copyLevel` picks a level by the template's spacing in pixels against `uCoarsePixels` = 4, at the copy's
     centre, not its nearest point (`paged-cull.wgsl.ts:288-306`; `gl/renderable/merged-paged-culler.ts:62`). It uses 3
     bits (`gl/compute/paged-cull.ts:69-77`). The strides are `8^L` with a `sqrt` scale, which assumes area, `d = 2`
     (`packages/model/src/formats/particles/pack.ts:239-246`). Splits use `isNear` (`:314-319`).
   - Gate 0's question 4 leaves this conditional.
   - Suggested change: decide in the draft that `copyLevel` reads the ladder's `j`, with the same `y₀`, `q` and spread.
     Template levels become the copy's stages, with strides by the template's `d` and the scale `s = (c·k)^(1/d)`. If
     templates stay apart, say so and drop "every target".

10. **Major. §3 "The cull's reach includes the correction" against §2 "by the copy's nearest point".** The two depend on
    each other in a circle: the level is chosen from the reach (`d - radius`, `paged-cull.wgsl.ts:647`), and the reach
    depends on the stage, which depends on the level. Today the reach is the member's invariant sphere
    (`paged.ts:1280`). The far "one sphere straight from its centre and reach" is the bounding sphere, so it is too
    large for any non-spherical shape.
    - Suggested change: the level comes from the uncorrected reach. The frustum, the clips (`clipSphereClass`) and the
      raster's size test use the chosen stage's corrected reach. The one sphere's radius comes from projected area
      (§3 already says so for fits), never from the reach.

11. **Major. §4 Picks and markers of far spheres.** "A sphere's marker the OR of the groups it covers" needs a
    per-sphere group range and an aggregation step on every mark. That cuts against `particle-store.md` §4 ("a hover
    of a few slots costs what it marks"). Today a stride's kept sphere shows its own group's marker. Picking also
    changes: "a pick at that distance the copy's" drops picking by group at distance without saying so.
    - Suggested change: far stages show the copy's aggregate marker (any group marked), kept as the store's marked count
      already is, per copy. Picks return the copy, which is stated as a change. A test: a far copy marked by one group
      shows the marker, and a pick returns the copy.

12. **Major. §4 "A copy as N spheres is a template of N spheres posed by the copy".** This is over-built. The store
    expands templates when pages are written, and "a list with templates stays one object of spheres"
    (`particle-store.md` §2). A template stage would mean expanding at cull time, or a second template path.
    - Suggested change: make the far spheres of a mesh or tube an ordinary spheres member, N spheres instanced per copy,
      exactly as a sphere target's stride is. That reuses the sphere object, the raster and the strides, and needs no
      new mechanism.

13. **Minor. §2 and §5: the count of levels.** "Any count of levels" contradicts 4 bits per level and 16 levels in two
    words. Twelve to sixteen levels sit oddly with the draft's own "more levels buy cost and choice, not calm".
    - Suggested change: say why twelve. Eight levels at `q ≈ 2.5` cover more than the chain's range, fit 3 bits (the
      templates' width, point 9) and fit one word per map. Otherwise state 16 as the cap.

14. **Minor. §2 and §3: units and orthographic views.** Nowhere is it stated that `y` is in Å a pixel covers (as
    `getLodPixelBoundary`) and that `D` is `lodPixelSize`, so that `ε` comes out in Å. An orthographic view draws one
    level for the whole view (`gl/renderable.ts:708-711`; `uCoarseOrtho`), and the draft does not mention it.

15. **Minor. §5 "A copy occludes whatever draws it, by its stage's reach".** The occluder is a density grid priming the
    depth pyramid (`gl/occluder-grid.ts`; `canvas3d/passes/hi-z.ts:155`), not a reach. A bounding reach is not
    conservative for occlusion, because the space behind a sparse copy would be culled.
    - Suggested change: say what occludes (the drawn stage's grid or depth, never its reach).

16. **Minor. §3 and §4: "fitted" names two things.** One is "fitted clusters" of particles (an option, not built; Gate
    0's question 7). The other is "a sphere tree cut at 1, 4, 16" for meshes without particles (built at FAR, per FAR's
    Done-when). Give them separate names, and state whether the sphere tree falls under question 7.

17. **Minor. Consequences and In the specs.** The table misses several sentences that change:
    - `levels-of-detail.md` §1's spread sentence (point 4), §4's memory and let-go rules (point 6), and §5's settling
      (point 7);
    - `particle-store.md` §2: "a level picked once (a mesh's, a tube's)", the merge key's `getMergeLodKey`, and the
      `MaxStoreTypeObjects` reason "one ladder of errors";
    - `sphere-raster.md` §1: eligibility under fades, and the raster rows and regions by stage.

    "Its buffers only grow today (a release is separate work, before FAR)" has no owner in the plan's lanes.

18. **Minor. Staging and lane order.**
    - SPREAD and METRIC are largely built: the spread is in `gl/renderable.ts:624-644`, and `getLevelChange` and
      `drawSettled` are in `packages/plugin/headless/src/_test/level-change.ts:11-77`. Their lanes should say what is
      left.
    - STRIDES runs before LADDER on the chain's `s_j`. Writing its formula in terms of a stage's `s(k)` (point 2) keeps
      it valid after LADDER.
    - MAP cannot start without point 3's layout and point 1's stride error. EXTRAS needs point 5's band records, and
      FAR needs the raster release.
    - In this order the lanes work, once those inputs are in the draft.

19. **Minor. Tests for the Done-when.** Some claims have no test:
    - "never by nothing": no frame in which a copy is in no region, across a make and a let-go;
    - "no double draw outside a band": each copy in exactly one stage's region outside a band, two inside one (a
      read-back of the regions, quick against a CPU model of the cull);
    - "the cull's cost follows the forms, not the levels": MAP's 4-against-12 timing, run on a scene with several kinds.

## Verdict

The direction is sound: one ladder, stages per target, a map by error, one cull. The draft is not ready for Gate 0
yet. It is ready after these changes:

- the ladder's band, units and stride error defined, with the change against the chain stated in numbers (1, 14);
- the radius scale per stage (2);
- a stage-table and region layout, raster included (3);
- the spread kept on every kind in the store (4);
- the band's two-region records with the fade from the cull (5);
- an always-made anchor stage (6);
- the time fades dropped or folded into settling (7);
- an "Off the store" section (8);
- templates on the ladder (9).

Points 10–12 can be settled in the draft or carried as named decisions for CORRECT and FAR.
