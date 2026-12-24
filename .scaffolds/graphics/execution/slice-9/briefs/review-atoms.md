# Lane REVIEW-ATOMS: a fresh review of the ATOMS thread as committed

**Model**: strong. **Base**: three commits, each by `git show`: `1560d19ec` (a pack's atoms read on the GPU by Gaussian
surfaces, kept for a list), `d1f29734f` (by molecular ones; a target's points measured once), `6867e158c` (a layout's
dimension estimated faster, kept in packs). Judged by how the code stands at `6bb577a4f`. Read only, by committed
content: another lane edits the checkout. Bugs and blocking risks first; nits in one closing line.

**Read**: [threads/atoms.md](../threads/atoms.md)'s Steps 1 to 3 and "What came of it", as claims to test;
`packages/graphics/_spec/particle-store.md`'s bullets on a pack's atoms; `packages/model/_spec/formats.md` on packs.

**Items**:

1. **The gather** (`packed-atoms-gather.ts`, `packed-atoms.wgsl.ts`): origin, scale, radii by type and the probe, group
   indices; a source's start not at a whole word, a target's last atoms, one atom, none; dispatches and buffers past a
   limit.
2. **The kept atoms** (`PackedAtomStore`): grown, let go, two lists of one pack, a list updated or destroyed while a
   surface is made, a context lost; a leak.
3. **What the CPU still plans by** (the box, the largest and mean radius): too tight anywhere, so that an atom or its
   neighbours are left out; the CPU's field where the GPU's is refused: its input made then, the same atoms.
4. **A target's points measured once** (`surface-points.ts`): the same octahedron and largest grid as measured before;
   degenerate points (one, two, in a line or plane, all in one place); kept by an object whose atoms can change.
5. **The dimension estimate**: the same values, small and large targets; a pack with it and one without both load.
6. **The tests**: each proves its name (fails without its change), no limit left changed when one fails, nothing slow
   in the quick lane.

**Where**: `git show`, `git grep`; no edit, no tests, no network.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix), each
confirmed by its whole path or only suspected; then what is sound.
