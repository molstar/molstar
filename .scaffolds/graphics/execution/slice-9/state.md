# State: slice-9   (updated at the scaffold's commit, by the orchestrator)

Branch: `claude/great-swartz-0a87de`   Head: `7f68f4bdb` (RESIDENT's close after it)

## Where it stands

GATE 1 passed (the author: "Left keyed by placement for now" on the moving instance's factor). Gate 0 agreed the
design ("Accept all, 4 lanes"). Stage 1 merged: REPRO's colour half, METRIC, SPREAD with its review's fixes
(SPREAD-FIX), STRIDES with level 0 whole and its review's fixes. REPRO's settling half: the membrane case fixed before
this work; the budget's path a followup. Item order and the moving instance's factor: followups.

## In progress

FADES closed ([threads/fades.md](threads/fades.md)): bands across render objects, in the page store and off it. GATE 3 passed (the author: "Pass GATE 3"); Stage 3 merged at
`48e5163a3`; SPHERE-STEP `84e68febb`; LADDER-RETIRE closed (`5483a467f`).

RESIDENT closed ([threads/resident.md](threads/resident.md)): GPU geometry off the store drawn with every copy resident,
its level picked on the GPU; from FAR's yeast measurements. A pack's atoms
read on the GPU since, kept for a list's later surfaces.

SWITCH closed ([threads/switch.md](threads/switch.md)): spheres to surfaces and back, a list or some of its copies.
ATOMS closed ([threads/atoms.md](threads/atoms.md)): surfaces' atoms read on the GPU, the octahedra's passes at load and the
molecular stall built.

FAR closed ([threads/far.md](threads/far.md)): surfaces and cartoons end in a target's octahedron, from 6 pixels
(`lodFarPixels`).
BLOBS closed ([threads/blobs.md](threads/blobs.md)): a list's blob surfaces made on the GPU.

## Checks of GATE 4 (passed, the author: "Pass.")

On `542e3e4f7`. Visual (WebGL2, WebGL1, WebGPU): 1,390 of 1,391, the one intermittent (followups). Heavy (core, io, model,
graphics, plugin, native GL and WebGPU): pass, core's `HashMap` ratio once over its bound, then under it alone. The yeast cell
in Chrome, low quality, tolerance 8, one run each: cartoons turn at 35 to 60 frames/s as before the last fixes; Gaussian and
blob surfaces at 58 to 60 at every distance. Switches of `yeast_atoms_3x3x3`, on the store and off it: no frame with copies
missing.

## Next

1. The last stage: the novice pass and its fix lane, the measurements at full size, GATE: last, FINALIZE.

## Blockers and open questions

- A target's given dimension (`@molstar/model`'s field): later work; STRIDES leaves the hook.
- The file-size check is red at the base: `merged.ts` past its baseline (SPREAD added to it), `common.ts` past its, and
  `paged.ts` and `representation.ts` over 1500 lines; given to the lanes that next grow them, split first.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks (`../../AGENTS.md`).

Closed: records/slice-9/levels-of-detail.md
