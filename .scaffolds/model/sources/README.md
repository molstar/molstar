# Sources

What the model work is drawn from (§sources). Each source says what it is, what we take, what we leave and why.
Sources point at the designs, never the other way (§self-contained); the designs restate every idea taken as the
package's own (manifest, §model-host-invariant).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **A host of the page store at scale** (read as input, never named) | an application drawing millions of particles in pages of a slot list, giving live targets other geometries | the need below, restated as the model's, with its evidence | its code, names and data |
| **The graphics scaffold's needs** (`../graphics/sources/README.md`) | the paged target object's needs, M1 among them, placed here when this scaffold started | M1 | the graphics side of the same change (G4), built there |
| **The package's code on `master`** (`f2754607c`) | `particle-slots.ts`, `particle-list.ts` (`withTargets`, `withPoses`, `isSamePoses`, `getMove`) | what a version's change says today | — |
| **The slot lists' plan** (`.v6/plans/particle-slots.md`) | the v6 plan the slot lists were built by: pages by start, a version's changes by identity | its decisions as the design restates them | its history and figures |

## Needs restated

Line numbers are `master` at `f2754607c`.

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| M1 | **A slot list's next version keeps a page whose particles are the same and whose targets alone changed**, reporting it as such, so a consumer keeps what it holds by slot. | `ParticleSlots.create` with `from` (`particle-slots.ts:170–189`) diffs the pages by identity: a replaced page is `posed` where `Particle.isSamePoses` (`particle-list.ts:1437–1439`: the same line of poses) holds, else removed and added. A page rebuilt by `ParticleList.withTargets` (`particle-list.ts:2038–2066`: the same particles, `movedFrom` of the same line with the identity move, another `targetMapping`) is not of the same poses' line, so it is removed and added. `getChanges` (`:221–223`) returns that diff | partly | `slice-1` |
