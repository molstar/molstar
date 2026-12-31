# State: slice-25

Branch: `graphics/slice-25`

## Where it stands

Built, reviewed, looked at by the author and through its last gate, on `master` at `d738416f5`. The figures are in
[drafts](drafts/figures.md), what is true now in `packages/graphics/_spec/levels-of-detail.md`, sections 1, 5, 6 and 9.
Open items are in `packages/graphics/TODO.md`. The fold-back is merged ([foldback.md](foldback.md)). Nothing pushed.

## Next

No plan is drafted: the author picks. From what is open:

- Opening with WebGPU: the sphere raster's farthest backs in a pipeline of their own (0.6 s until all is made).
- Without WebGPU: coarser surfaces for the largest molecules in a whole view; one large molecule's surface made without
  a freeze.
- `slice-7`'s Gate 0: the canvas and its images as their settings say.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks (`../../AGENTS.md`).

Closed: records/slice-25/faster-opening.md
