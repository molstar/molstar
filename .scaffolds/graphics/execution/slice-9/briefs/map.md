# Lane MAP: a member's row as its map, regions by stage

**Model**: strong (the page store's cull, its records and regions, the vertex stage and the raster). **Base**:
`lane/slice-9-ladder` at `3345ce924` or later (`git reset --hard lane/slice-9-ladder` first, then
`git log --oneline -1`; stop otherwise): LADDER is still in its fix round's checks, and you are rebased on its merge.
Branch `lane/slice-9-map`. Beside you: LADDER finishing its checks in its own worktree (do not touch its branch).
CORRECT follows you.

**Why**: Stage 2 (G36, G37). A level is a distance on the ladder; what a member draws there is its own (a stage). Four
levels a member and a level's ranges in the merge key hold every kind to one chain; the map lets a membrane change to a
surface earlier than a protein, and several kinds of a copy come from one cull. The author: "Accept all, 4 lanes" at
Gate 0 (questions 3, 5, 8, 9 as recommended), and on the levels' count: "flexible enough for later changes (without
compromising perf/memory)", a non-managed structure on the same ladder.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §1, §2 (the fine bands, `F` and
`L`), §3's "The map by error", §5 (the row, the stage table, regions, draws, merges, a template copy's stage), §6's
fallback (the anchor), §7; [design/page-store.md](../../../design/page-store.md) as §5 amends it;
[survey.md](../survey.md); `packages/graphics/_spec/levels-of-detail.md` and `page-store.md`; the plan's Done-when
for MAP and the cull's time row in Measurements; LADDER's findings row.

**Items**, a commit at each:

1. **The layout's check**: today's member row (`memberLevels`, three vec4s) against §5's (16 B, or 20 B with a second
   map word; a 32 B stage table row). Count what each stage needs on today's kinds (sphere strides, a template's
   coarse stages, a surface's levels): if a field does not fit, report it and stop before item 2. Proof: the table in
   the report.
2. **The row and the stage table**: the member's map at 4 bits a level, one word up to 8 levels and two above, the
   width a store's own (its members' largest level), never a copy's; its first stage row, its stage count, flags. The
   stage table: object, first and count, stride, scale, corrected reach, largest sphere, flags (made, may stand in,
   anchor). `F` and `L` from LADDER's constants, never written into the layout. Proof: a quick test of the packing
   both widths; a store without fine-band stages at 16 B.
3. **Regions and records by stage row**: a region a stage row (the member's first plus the stage index), the raster's
   by `uRasterBase` plus the row; a member's record in each object its stages are of. Each copy in exactly one stage's
   region (no band yet: FADES). Proof: a read-back against a CPU model of the cull, quick where it can be, a Dawn case
   on a store of three kinds of maps.
4. **Draws and lookups**: an object draws a list a stage index, `uLodLevel` the index; the vertex stage and the raster
   read scale, stride and first from the stage row (for `segmentLod`'s vec4 by level). The key without level ranges
   (`getStoreObjectKey`). A template copy's stage in its three bits. Proof: the page-store suites unchanged in image;
   a store where two members map one level to different stages (a membrane's surface against a protein's stride).
5. **The fallback**: a stage not made draws the member's anchor (always made), a finer made stage only where its flag
   says it may stand in. Proof: a Dawn case with a stage held unmade.
6. **The measurement**: the cull's time on a scene of several kinds, four levels against all `L` (budget: within 10 %);
   popping, frame time and primitives against the parent on LADDER's four scenes (not above). Images with and without
   the tint, saved to a folder named in the report.
7. **The specs**: `levels-of-detail.md` and `page-store.md`, rules and reasons, no figures; code citations updated.

**How**: minimal code; one source for the layout's offsets (TS, WGSL generated or checked against it). Off the store is
LADDER's (§7: an object stores its ranges, no map): do not move it. Files within the module size: `merged.ts`,
`common.ts`, `paged.ts` and `representation.ts` red at the base: a lane that must grow one splits it first, by what
changes together, in a commit that moves code only.

**Where**: a worktree on `lane/slice-9-map`. Touches `gl/compute/paged-cull.ts`, `gl/webgpu/shader/paged-cull.wgsl.ts`,
the sphere vertex stages and the raster's lookup, `renderable/merged*.ts` (the store's key), the store's member writer
in `repr/particles/representation/target/`, their tests, the specs. Out of scope: band fades (FADES), size corrections
(CORRECT), extras across kinds (EXTRAS), far spheres (FAR), WebGL and the merged objects, apps. Headers: every modified
file gets `@author Alexander Rose <alexander.rose@weirdbyte.de>` if missing and its copyright year to 2026. Hot files
never staged: `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. Never
touch the network.

**Checks**, each its own command, at your first end (a fix round runs only what its changes reach):

- `npx tsc -b --force` once at the start, then `npx tsc -b`;
- `pnpm test:unit packages/graphics packages/plugin/headless packages/model`;
- `pnpm test:native -- medium packages/graphics/src/gl/_test`;
- `pnpm test:native -- webgpu` on your Dawn cases and `packages/plugin/headless/src/_test/` `webgpu-paged-cull`,
  `webgpu-gpu-culling`, `webgpu-sphere-raster`, `webgpu-sphere-resolve`, `webgpu-level-change`,
  `webgpu-particle-target-levels`, `webgpu-surface-levels`, `webgpu-two-phase-culling`, `webgpu-sheet-strides`,
  `webgpu-particle-nested-far`, `webgpu-particle-nested`, `webgpu-particle-slots`, `webgpu-ladder`, and every test
  whose file names `lod`, `levels` or `paged` (a timeout of 120 s or more; read the exit code);
- `pnpm lint`, `pnpm format:check` on the files you changed;
- `node scripts/workspace/assets.mjs` then `pnpm check:workspace`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/graphics` (none may grow past the base).

**Commit as you go**; no Co-Authored-By trailer.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it), or item 1 finds the layout short, or the cull's time is past its budget and a
change within the design does not bring it back (report the figures).

**Report** (under 900 words): commits; each item with its proof and its failure at the parent; each check with its
exit code and count; the cull's time and the four scenes' figures before and after; the images' folder; changed
expectations and why; the files split; drift and followups.
