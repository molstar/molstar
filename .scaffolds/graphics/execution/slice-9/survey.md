# Survey: slice-9

What exists for levels of detail, by draw path, before the ladder draft is revised. Paths are under
`packages/graphics/src/` unless named otherwise; `file:line`.

## 1. Paths and which one a scene takes

| Path | Where the level is picked | Levels at most |
|---|---|---|
| Page store (WebGPU) | `gl/webgpu/shader/paged-cull.wgsl.ts:637-660`, a particle instance's level by its member's row; the vertex stage takes it (`dCulledPaged`, `gl/webgpu/shader/chunks/varyings.wgsl.ts:117-120`, `:163-170`) | 4 (`min(ranges.count, 4u)` `:653`) |
| Template copies in the store | `copyLevel` a copy's coarse level by its spacing in pixels, one level a halving (`paged-cull.wgsl.ts:288-306`); split copies by `isNear` (`:314-319`, `:622-625`) | 7 (three bits, `gl/compute/paged-cull.ts:69-77`) |
| Merged objects, GPU cull (WebGPU) | `sphereLevels` bits by range overlap times the spread's bounds (`gl/webgpu/shader/cell-cull.wgsl.ts:172-195`); `nearestLevels` for ranges (`:288-300`) | 4 (`uLevels` m4, `gl/compute/cell-cull.ts:30,149`) |
| Merged or plain objects, CPU cull (WebGL; objects not GPU-culled) | `cullSegment` (`gl/renderable.ts:1165-1290`): a draw list a level, `lodMin`/`lodMax` widened by the spread (`:1078`, `:1095-1099`) | the value's length; merged members 4 (`aSegmentLod` vec4, `uLodLevel = min(j, 3)` `:1066-1105`) |
| Vertex stages | `assign_lod_factor` (spheres, points: `lodAt` size fade, `gl/webgpu/shader/chunks/lod.wgsl.ts:51-54`; `varyings.wgsl.ts:104-133`; GLSL `gl/webgl/shader/chunks/assign-lod-factor.glsl.ts:36-55`); `cull_level_instance` (ranges: nearest point, dither band `vLevelFade`, `varyings.wgsl.ts:140-190`; GLSL switches, no fade, `assign-lod-factor.glsl.ts:15-34`) | 4 (`clamp(uLodLevel,0,3)`) |
| Sphere raster | per instance `lodAt` with spread, or the page store's picked level (`gl/webgpu/shader/sphere-raster.wgsl.ts:497-506`); ranges from `LodView.getRange` (`gl/compute/sphere-raster.ts:668-678`) | 4 (`MaxSphereRasterLevels`, `sphere-raster.ts:63`); raster rows a vec4 a member (`paged-cull.wgsl.ts:541`) |

Which path: `repr/particles/representation/target/representation.ts:693-704`. The page store when the graphics
cull on the GPU (`canCullOnGpu`, `gl/renderable/merge-key.ts:366-375`: WebGPU) and the list is a slot list
(`pages`), a list with templates whose leaves are all spheres (`isNestedPagedDrawable`,
`paged-targets.ts:33-45`), or a flat list whose every target is spheres (`isPagedDrawable` `:52-63`, read as a
whole tile view). Otherwise (WebGL, or a flat list with a cartoon or surface target) per-target visuals merged by
type (`mergedByType`), culled by the cell cull or `cullSegment`. A slot list's store holds objects of four kinds
(`StoreKind` `paged-targets.ts:66`; `getStoreKind` `:79-106`).

## 2. What a level is today

- **`LodLevelsValue`** (`gl/renderable.ts:589-615`; the geometry's copy `geo/geometry/lod-levels.ts:40-79`): per level
  `[min, max, count, scale, stride, first?, level?]`, with `pixelSize`, `ranges`, `fade`, `isoBases`, `base`,
  `sizeFactor`. Ranges are stored in Å-a-pixel-covers and turned into view depth by `LodView.getRange`
  (`renderable.ts:693-713`); orthographic draws one level for the whole view (`:708-711`).
- **Spheres and points**: `LodPixelChain` strides 1, 10, 100, 1000, scale biases 1, 3, 2.7, 2.3
  (`lod-levels.ts:154-159`); `getLodPixelBoundary` = `2·1.7·stride^(1/bias)/D` (`:89-91`), i.e. 3.4, 7.3, 18.7
  over `D` (ratios 2.15, 2.55); scale `stride^(1/bias)` (`:124`); strides nested and adjusted by
  `sizeFactor^bias` (`:131-148`). Four levels by the chain's length (`getLodPixelLevelCount` `:173-175`).
- **Coarse sites (`base`)**: items every `base`-th of a whole, levels finer than `base` drawn as the first not finer
  (`lod-levels.ts:100-129`, `:206-208`); a mesh of coarse sites sized by `cbrt(stride)`
  (`repr/particles/representation/target/sites.ts:232-235`).
- **Template coarse levels**: level `L` every `8^L`-th particle, a run's scale `sqrt(kept ratio)` (area kept)
  (`packages/model/src/formats/particles/pack.ts:239-246`; `ParticleNesting.getTemplateLevels`
  `packages/model/src/model/particles/particle-nesting.ts:586`); entry word bits 26-31
  (`gl/compute/paged-cull.ts:69-77`, written `:1364-1365`); picked at `PagedCoarsePixels = 4`
  (`gl/renderable/merged-paged-culler.ts:62`, `:366-370`). Already a ratio-2 ladder in spacing, stride `8` (compact).
- **Meshes**: ranges of one index buffer (`geo/geometry/mesh/mesh-levels.ts:57-131`), boundary `error/tolerance`,
  `MeshLodTolerance = 2`, `MeshLodFade = 0.1`, `MaxMeshLodLevels = 4` (`:34-43`); `standsFor` lets a coarser mesh draw
  a finer level's range (`:52-55`); `cutMeshLodLevels` (`:142`).
- **Surfaces**: grids at least twice apart, `MaxSurfaceLevels = 4` (`repr/structure/visual/util/surface-levels.ts:50`,
  `:82-91`); boundary `SurfaceLevelError·grid/tolerance` (`:62`, `:128`). Targets: `setTargetSurfaceLevels`, a level
  without a surface takes the one before's (finer) (`repr/particles/representation/target/surface-levels.ts:30-52`).
  GPU surfaces in the store: grids 1, 2, 4, 8 (`gaussian-surface.ts:61-76`), a finer level a surface of its own per
  arena, `isoBases` (`paged-surface-levels.ts:115`; `StoreObject.extras` `paged.ts:217`, `:613-661`).
- **Tubes and cartoons**: `Tubes.setLevels` by trace errors (`geo/geometry/tubes/tubes.ts:100-121`;
  `repr/structure/visual/polymer-trace-tube.ts:102-116`, fade `MeshLodFade` `:306`); in the store one object a finest
  grid (`getStoreObjectKey` `paged-targets.ts:136-147`).
- **Where four lives**: `MaxCullLevels` (`gl/compute/cell-cull.ts:30`), `uLevels` m4 (`paged-cull.ts:217`,
  `cell-cull.ts:149`), the member row's vec4 mins/maxs (`paged-cull.wgsl.ts:507-531`, `PagedLevelRowFloats = 12`
  `paged-cull.ts:648`), raster rows (`paged-cull.wgsl.ts:541`), `aSegmentLod` (`varyings.wgsl.ts:112`),
  `MaxSphereRasterLevels`, `MaxMeshLodLevels`, `MaxSurfaceLevels`, `LodPixelChain`. Regions are
  `member · levelCount + level` (`paged-cull.wgsl.ts:557-564`), so region counts follow the levels, not a constant.

## 3. Where a level is decided

- **Distance** is view depth from the camera plane (`uCameraPlane`), not Euclidean, everywhere above.
- **By centre** (spheres, points; cell-cull overlap) vs **by nearest point** (`levelNearest`: meshes, tubes;
  `paged-cull.wgsl.ts:642-646`; `cull_level_instance` `varyings.wgsl.ts:148-156`). In the store `levelNearest` is a
  per-object flag copied to each member's row (`merged-paged-culler.ts:194-222`, `:1664`).
- **Pixel size**: spheres by `lodPixelSize` (presets `lod-levels.ts:178`); meshes, tubes and surfaces by their
  tolerance; template copies by spacing against `PagedCoarsePixels`; budget bias `PagedMaxCoarseBias`
  (`paged-cull.ts:627-646`).
- **Fade bands**: meshes and tubes dither over `fade` (0.1) off the store (`varyings.wgsl.ts:171-177`); spheres have
  no band (`uLod.z` is `fade ?? 0`, `renderable.ts:1117`) and switch; WebGL meshes switch; the store picks one level
  (first range that holds it, finer first, `paged-cull.wgsl.ts:653-658`): no dither there.
- **Boundary spread**: built. `LevelSpread = 0.5` (`1 ± ¼`, `renderable.ts:624-628`), `getLevelSpread` (`:634-644`),
  `levelSpreadAt` (`lod.wgsl.ts:30-34`; GLSL `common-vert-params.glsl.ts:190-203`, none on WebGL1),
  `setInstanceSpreads` (`renderable.ts:104-109`), `LodView.spread` (`:672`). Applied in the store to every member's
  level, meshes and tubes included (`paged-cull.wgsl.ts:651`), to copies (`:301`) and splits (`:318`); off the store
  to spheres and points alone.
- **Wants**: `LevelsOnDemand` (`repr/levels-on-demand.ts`), cooldown `letGoCooldownMs: 1000` (`:109`); the store's
  surfaces by the cull's read-back records, `PagedWantsMs = 200` (`merged-paged-culler.ts:54`); `MergedWantsTimes`
  (`gl/renderable/merged.ts:579`).
- **Near region**: finer levels of the copies near the view, `NearRemakeMs = 100`
  (`repr/particles/representation/target/near-copies.ts:27`; `representation.ts:285`); not in the store.
- **Fallback**: coarser always (`refresh`: a level draws only where every coarser one does,
  `levels-on-demand.ts:165-174`); in the store a level's row names the finest surface made at it or coarser
  (`paged-surface-levels.ts` header); meshes via `standsFor` (coarser standing for finer); target surfaces a
  missing coarse level takes the finer one's (`surface-levels.ts:49-50`). No stand-in flag.

## 4. Size and colour corrections; debug aids

- **Radius scale**: sphere levels' `scale` (`lod-levels.ts:124`), into `lodFactor` (`varyings.wgsl.ts:105-131`), a
  merged member's own by `aSegmentLod`; template levels by the run's scale (`pack.ts:244`). In the store the cull's
  reach is the member's invariant bounding sphere (`paged.ts:1280`): no level's scale in it; the raster rows carry
  the largest sphere at each level's scale (`paged-cull.wgsl.ts:541`).
- **No** surface normal offset, no tube width scale, no mesh volume correction exist.
- **Site colour**: blended by the sphere's on-screen radius without `lodFactor` or instance scale
  (`gl/webgl/shader/chunks/assign-site-color.glsl.ts:8-38`; `gl/webgpu/shader/chunks/site-color.wgsl.ts`;
  `repr/particles/representation/target/site-color.ts`). A coarse level draws its kept item's colour.
- **Debug**: `debugLevels` tint by `uLodIndex` (`gl/renderer.ts:352`, `:1871-1873`; `material.wgsl.ts:31`,
  `:253-262`; a surface's own level index, `LodLevelsValue` `level`); `freezeLevels` (`renderer.ts:347`,
  `:1190-1193`); popping metric `getLevelChange`, `drawSettled`
  (`packages/plugin/headless/src/_test/level-change.ts:11-77`) and level tests beside it
  (`webgpu-*-levels.test.ts`, `webgpu-level-change.test.ts`).

## 5. The draft's sections against the code

| § | Verdict | What changes, where |
|---|---|---|
| 1 Levels and stages | written new (types); reuses `LodLevelsValue` per stage | stage record and member map: new beside `geo/geometry/lod-levels.ts`; empty stage = today's empty record (reach < 0, `paged.ts:187`) |
| 2 Ladder by rule | adapted | `getLodPixelBoundary`/`LodView.getRange` (`lod-levels.ts:89`, `renderable.ts:693`) become `y₀·q^j`; surfaces (1,2,4,8 grids) and template levels are already ratio 2; `LodPixelChain` is not (2.15, 2.55) |
| 2 Level once a copy, nearest point | reused / adapted | `levelNearest` exists per object (`paged-cull.wgsl.ts:642`); becomes per member row; template copies picked at the centre (`:298`) |
| 2 Spread by placement | reused as is | built (`renderable.ts:624-644`, `lod.wgsl.ts:30`); the "spheres only" scope differs from the store (§3 above) |
| 3 Map by error | adapted | errors exist for meshes, surfaces, tubes (`mesh-levels.ts:57`, `surface-levels.ts:128`, `tubes.ts:100`); spheres need a stride error; map lookup new in `paged-cull.wgsl.ts` `memberLevels` |
| 3 Strides by dimension | adapted | `getNestedStrides` (`lod-levels.ts:140`) takes `d`; template levels' fixed `8^L` (`pack.ts:241`) and `sqrt` scale (area, d=2) are inconsistent with each other today |
| 3 Size corrections | radius reused; others written new | tube `1/cos(π/n)`, surface offset: new in `tubes.ts`, surface makers; reach with correction: `paged.ts:1280`, `clipSphereClass` |
| 4 Spheres as far stage | written new | template-of-N-spheres for meshes/tubes; reuse `expanded.ts` copies, raster (`sphere-raster.ts`, eligibility `isSphereRasterEligible`) |
| 5 One cull, stages in objects | adapted | `StoreObject.extras` (`paged.ts:217`) generalises across kinds; rows `PagedLevelRowFloats` (`paged-cull.ts:648`) become the map; regions `regionOf` (`paged-cull.wgsl.ts:557`) by stage; `getStoreObjectKey` drops `getMergeLodKey` (`paged-targets.ts:136-147`); every vec4/m4 above widened |
| 6 Fades, fallback | adapted | dither exists only off the store (`varyings.wgsl.ts:171`); store needs it; fallback is coarser-only (`levels-on-demand.ts:165`) and the spec §1 says so; stand-in flag new; cooldown 1 s today, draft 30 s |
