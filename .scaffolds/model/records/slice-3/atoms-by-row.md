# slice-3: each atom its own values, whatever order and ids a file has

## Asked

- "a quick slice [...] that includes the done work but also does a wider review of such issues and see if any refactoring
  would be beneficial": the two commits split off the graphics layer's `slice-30` are its first part.

## Decided

- An atom has three numbers (row in the file, row in its model, place in the hierarchy); what is given per atom beside
  the hierarchy goes by the row in the model. `model.md` section 2.
- A type for the row (`AtomRow`), one helper for values by rows (`Model.orderByAtoms`), one for bonds by ids
  (`common/atom-rows.ts`). `formats.md` section 2. Not taken: rewriting how a frame is reordered in place.
- Partial charges are per model, as a file of docking poses gives them.
- Kept small: only what puts a value on the wrong atom or loses it; the rest goes to the package's TODO.

## Delivered

| Part | What | Verified by |
|---|---|---|
| the two commits | frames and listed bonds by rows; LAMMPS data in id order; charges by the model's atoms | their tests, two reviews |
| the review of the readers | one molecule through every reader in several orders, ids and models (`atom-order.test.ts`): bonds of V3000 MOL and SDF, charges of several PDBQT or PQR models, a CIF core bond to an atom that is not there | planted faults; a fresh reviewer |
| after the review | the charge colors of another pose (the slice's own fault); anisotropy of each model of a PDB file (older) | a test each, planted faults |

Quick, medium, WebGPU and heavy lanes ran; the heavy failures are time bounds outside the slice.

## Learned

- A fixture is checked against the format, not only against the reader: a PSF file with ids from 11 on looked like a
  fault of the reader, but the format numbers atoms 1 to N.
- Models that share a hierarchy share its `atomSourceIndex`, which is then the first model's.
- A value that starts to differ between models of one hierarchy needs a context hash in every theme that reads it.

## Left open

- `molstar_bond_site` without a model number; `atom_index` in a later model: `packages/model/TODO.md`.

## Self-check

The principles did not change.
