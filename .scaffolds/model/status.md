# @molstar/model: status

`@molstar/model` is Mol\*'s molecular data without graphics, specified in `packages/model/_spec/`. This scaffold is
partial and new: its one design describes the particle slot lists as they stand on `master`; one work is planned.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | the code read, one need restated (M1) | [sources/README.md](sources/README.md) |
| designs | slot lists and a version's changes, as they stand | [design/README.md](design/README.md) |

## Covered and not covered

Covered: the particle slot lists (`src/model/particles/particle-slots.ts`, and `particle-list.ts` where a slot list's
change reads it). Not covered yet, each to join when a work builds in it: models, structures, units, selections and
queries, volumes, sequences, custom properties, formats, the particle tiles, views and nesting, the package's
`AGENTS.md` (none exists; the scaffold's pointer is the root table's alone).

## Open

| Work | Items | Folder |
|---|---|---|
| `slice-1` | a page whose targets alone changed kept by a slot list's next version (M1) | `execution/slice-1/` |

## Next

`slice-1`'s Gate 0, then its one lane. The graphics scaffold's `slice-3` (a target's geometry replaced in place) builds
on it: its TARGETS lane waits for this slice's merge.
