# Draft: a selection of any kind (SELECTION-ANY)

Agreed "As recommended" (the author, 2026-11-27), now in `selection.md` › A selection of any kind. Asked (2026-11-27: "basically our 'selection manager/model' should be able to persist any kind of
selection. and the depeding on the UI that uses we filter that. And this shoudl lead to clipping volumes etc. and also
this means there is a gap in the 'granularities' .. e.g. to be able to select entire 'shape' (since currernlt it's
usally always a 'group')"). Amends `selection.md` and `interaction.md` once agreed.

## What is there

- **Ours**: the selection is `ReadonlyMap<Ref, StructureElement.Loci>` (plugin `selection/model.ts`): a click on a
  volume, a shape or a particle hovers and labels, never selects. `selection.md` names no other kind.
- **v5**: `LociSelectManager.toggle` marks any loci on its representation (`MarkerAction.Select`), but its store (the
  structure selection manager) keeps structures only: a volume's selected cells were drawn and lost (not read by any
  action, gone on a rebuild, not in a session).
- **The engine**: `Loci` is already the union (`model/loci.ts`: structure elements, bonds, shapes and shape groups,
  volumes, isosurfaces, volume cells and segments, particles), with `areEqual`, `isEmpty`, `remap`, bounding spheres,
  and `Loci.Granularity`, whose levels past `structure` act on structures only (a shape group's and a volume cell's
  only level up is `structure`: the whole shape or volume).

## The model

- **A selection holds parts of any kind, by node**: `ReadonlyMap<Ref, SelectionPart>`, a part one of
  `structure` (`StructureElement.Loci`, as today), `volume` (cells, segments or the whole volume, one `Volume.*.Loci`),
  `shape` (groups, instances or the whole shape), `particles` (`Particle.Loci`). A node holds one part (its kind's).
- **Each kind an adapter** (one small module each, lazy past structures): add, subtract, toggle, extend (Shift's span
  where the kind is ordered: residues, particles by index, cells by index; else a toggle), is-empty, count and words
  ("14 cells", "1 shape"), bounding sphere, remap on a rebuild (the engine's `remap`), and the history's entry for it.
- **Commands take any kind**: `selection.set`, `.toggle`, `.extend`, `.clear`, `.restore` take a part; a structure
  query stays the structure way in. The canvas mark draws every part on its representations (SELECT-3's mark color for
  all kinds). As structures': view state, never saved and never an undo step; the selection history covers every kind.

## Consumers filter

| Consumer | Reads | With no part of its kind |
| --- | --- | --- |
| Color, Show as, Make a component, Superpose, Move, Measure's atoms, the sequence band | structure parts | greyed, "Select atoms first" |
| Clipping (placed from the selection), Focus, the camera's frame, Expand to, Around | every part (a bounding sphere, a box) | (none: any part works) |
| A volume's tools (level from a region, Export's cut) | volume parts | greyed with the reason |
| The summary chip and Selection's head | every part, by kind: "2 residues · 14 volume cells · 1 shape" | |
| Invert, Select all | within the kinds already selected (per node); Select all with nothing selected: structures, as now | |

A section reading one kind says what it uses when the selection holds others ("Colors the 2 residues; volume cells
are not colored").

## Granularities

The picking level menu shows the levels of the kinds in the scene (or under the cursor's node), one group each:

| Kind | Levels |
| --- | --- |
| Structure | Atom, Residue, Chain, Entity, Model, Operator, Structure; All instances (as now) |
| Volume | Cell, Segment (a segmentation only), Whole volume |
| Shape | Group, Instance, Whole shape (new: today a pick is always a group) |
| Particles | Particle, Whole list |

One level per kind is kept (`selection.granularity` becomes per kind), each kind's default its finest but structures'
(Residue, as now). The engine's `Loci.Granularity` gains the volume, shape and particle levels (an engine change: a
small one, in `model/loci.ts`, with its tests).

## What it changes for clipping

Front away, Slab and Around it place from any part's bounding sphere or box: a volume's selected region gets a cut
(the author's "this shoudl lead to clipping volumes etc."). Clip this… on a node's row needs no selection (CLIPPING-2).

## Asks

1. A node holds one part of its kind; a structure node's volume (a streamed density) is its own node, its own part.
2. Shift's extend for unordered kinds (a shape's groups): a toggle. Or by index order where groups are numbered.
3. Particles: in now (their picks exist), or with the particle tools later.
4. The engine's granularity additions in `@molstar/model` (an engine change, measured: none on the hot path).

## In the specs (when agreed)

plugin › Selection (the model, the adapters, the commands), › Bindings (the levels); viewer › Selection (the chip, the
sections' reasons), › Canvas toolbar (the level menu); `@molstar/model`'s Loci granularity.
