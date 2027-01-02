# @molstar/model: status

`@molstar/model` is Mol\*'s molecular data without graphics, specified in `packages/model/_spec/`. This scaffold is
partial and new: its one design describes the particle slot lists. `slice-1` closed (retargeted pages), `slice-3` too (each atom its own values); `slice-2` is planned, at its Gate 0.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | the code read, three needs restated (M1–M3) | [sources/README.md](sources/README.md) |
| retargeted pages | a page given other targets alone kept by the next version (`slice-1`) | `packages/model/_spec/model.md` section 5 |
| rows of atoms | positions, charges, bonds and anisotropy on the right atom, whatever order, ids and models a file has (`slice-3`) | `packages/model/_spec/model.md` section 2, `formats.md` section 2 |
| designs | slot lists and a version's changes, as they stand | [design/README.md](design/README.md) |

## Covered and not covered

Covered: the particle slot lists (`src/model/particles/particle-slots.ts`, and `particle-list.ts` where a slot list's
change reads it). Not covered yet, each to join when a work builds in it: models, structures, units, selections and
queries, volumes, sequences, custom properties, formats, the particle tiles, views and nesting, the package's
`AGENTS.md` (none exists; the scaffold's pointer is the root table's alone).

## Open

| Work | Items | Folder |
|---|---|---|
| `slice-2` (at Gate 0) | a density-server block's grid with no `Volume` (M2); the volume server's header and URLs (M3) | `execution/slice-2/` |

## Next

`slice-2`'s Gate 0.
