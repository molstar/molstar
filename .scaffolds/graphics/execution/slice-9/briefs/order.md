# Lane ORDER: sites and copies in a spatial order, so a stride draws no pattern

**Model**: strong. **Base**: `claude/great-swartz-0a87de` at `6b6efbc90` or later (`git checkout -B
lane/slice-9-order claude/great-swartz-0a87de`, then `git log --oneline -1`). The lighter loop applies
([loop.md](../loop.md)). Beside you: CORRECT and GPU-SURFACE-OFFSET in the cull and the surfaces (do not touch them).

**Why**: a level keeps every stride-th item in the data's order, so a lattice whose rows are a multiple of the stride
draws lines, and lipids of 5–20 beads keep the same bead (one leaflet, tails only). The same for copies taken by order
(a coarse sample of copies, copies dropped by a budget or a stride). The author: "Start both" (`followups.md`, "Order
so a stride cannot draw a pattern").

**Read**: `packages/model/src/model/particles/particle-list.ts` (the sites), how sites are loaded and coarsened
(`coarsen`, `layout-dimension.ts`), where strides pick items (`geo/geometry/lod-levels.ts`, the store's member
writer), where copies are sampled by order; how the volume dots order theirs (Morton).

**Items**, a commit each with a test that fails without it:

1. **Sites in Morton order** once at load (or when the pack is written, if that is where order is fixed: say which),
   picks, labels and colours through a remap (a 4 B index a site, or the data stored reordered: pick and measure).
   Test: a row lattice whose row length is a multiple of the stride draws no lines at each level (coverage of the
   projected footprint, as STRIDES' test); a lipid of 10 beads keeps both leaflets.
2. **Copies by space or hash**, wherever copies are taken by order. Test: a coarse sample of a regular field of
   copies covers it evenly.
3. **The cost**: load time and memory on the largest pack in the `.benchmark` folder of the main checkout, before
   and after.
4. **The spec**: `levels-of-detail.md` (and the model's `_spec` if it states site order), a line each.

**Where**: a worktree on `lane/slice-9-order`; `@molstar/model`, the particle pack writer, the stride pickers. Headers:
`@author Alexander Rose <alexander.rose@weirdbyte.de>` if missing, year 2026. Never stage `pnpm-lock.yaml`,
`packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. No network.

**Checks**: only the test files your change reaches, by path; never a whole lane.

**Stop only** for a public API, a pack format question you cannot settle (the pack format is unreleased: change it
freely, no compatibility), a loosened check, or a refused step.

**Report** (under 500 words): commits; proofs and failures without; test files run with exit codes; the cost before
and after; trade-offs with a recommendation.

## Second round (the author: "Send both back")

1. **Truly in place**: the permutation applied by walking its cycles, a bit a site marking those done (no `slice()`
   copy of any array); a test that the arrays given are the ones returned and that the result matches the copying
   version.
2. **Where the load's time goes**: the Morton codes, the sort, the moves, the tie scramble, timed apart on the largest
   mmCIF; say which to cut and cut what is cheap to cut.
3. **Optional for mmCIF, always for packs**: a reader option (off by default) orders an mmCIF's sites; a pack is always
   written in order (as now). A test each way.
4. **Report**: the load before and after on the largest mmCIF, with and without the option; the write time of a pack.
