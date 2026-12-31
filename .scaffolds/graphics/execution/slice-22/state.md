# State: slice-22

Branch: `graphics/slice-22`

## Where it stands

Built, reviewed, looked at by the author and through its last gate. The figures are in [drafts](drafts/figures.md), what
is true now in `packages/graphics/_spec/particle-store.md`, section 2. Open items are in `packages/graphics/TODO.md`.
The fold-back is merged ([foldback.md](foldback.md)). Nothing pushed.

## Next

No plan is drafted: the author picks. From what is open:

- Large packs open faster: blocks of 0.25 to 0.5 s while one loads; 39 s for `MG_1184` without WebGPU.
- The older faults of the store's cull on the TODO, and `isg_mature` close up.
- `slice-7`'s Gate 0: the canvas and its images as their settings say.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks (`../../AGENTS.md`).

Closed: records/slice-22/faster-cull.md
