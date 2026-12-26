# Parts for superposition, transforms and everything else the plugin can do

<!-- A draft of 2026-12-24, on the author's question ("how do we expose things like structure superposition (the TM-align etc), custom transforms, etc?");
     read by a reviewer with a probe and revised the same day; built 2026-12-25 without `instances` (the parts' `_spec` §9, §10). Beside cdn-and-call.md (the parts) and controls.md. -->

## What is there

- `superposition.by-chains`, `.by-tm-align`, `.by-database` (UniProt), `.by-ligands`, `.by-atoms`: RMSD and how many were paired; the TM-score with TM-align only.
- `move.set` (position and rotation, or a matrix), `.nudge`, `.reset`, a handle to drag; of a structure, component, shape, volume, particles.
- MolViewSpec has `transform` and `instance` on a structure, component, volume and shape, and no superposition: one is kept as its matrix.
- Both see where a document put a structure since 2026-12-24 (`engine/decorators.ts`): a person's move is one cell of its own after the document's, and Reset goes
  back to the document's place.

## Mended after the parts were built (2026-12-25; it goes before what the decision below says)

1. **Beside is "of each", here too**: `structure('1cbs'), structure('1cbr'), superpose()` puts every other one on the first; inside, that one. The structure it is onto stays.
2. **No transform inside `show`**: a `show` has a place and options, no parts inside. A part moved alone is the structure twice (`ref`), a `show` each. `instances` waits for the
   same reason: a label, a focus and a distance would be of every copy at once.
3. **Measured by one read command of the plugin**, `superposition.measure` (matrix, RMSD, how many paired; nothing written): the five that move are it and *apply*. So a page
   without parts has it too, and no part reaches into the engine.
4. **A wrong value refuses its part**: an `onto` that is not there, a cycle, no match, a matrix that is no turn and shift are issues with the line to write; the structure stays as loaded.
5. **`definePart`'s `make` gives back what it made or a function that takes it away**; made again when its value or its structure is another, never because of the rest of the picture.
   The record is the view's, as a focus's is: not in a session.

6. **After the second reading** (2026-12-25): placed by the pruned fit, both RMSDs said; the two chains that align best, in the plugin, for the panel, `matchmaker` and
   `superpose`; `dihedral` and `spin` are parts; each command of a `make` is a group of its own, so one that never ends holds nobody; an undo never takes the page's update
   back (`mount`, for documents and parts). A label inside a structure cannot be always in front: a clamp to the near plane in the text shaders would do it (not begun).

## Decision (proposed)

**1. Two kinds of part.** One **describes**: it gives parts or nodes of the one document, and may wait for a result. `superpose`, `transform` and nearly every flavor
are this kind. One **makes**: cells of its own in the plugin (point 5).

**2. `superpose`: onto what, then how, then what to do with what it found:**

```ts
superpose(onto?: string, how?: How, then?: (r: { rmsd: number; paired: number; tmScore?: number }) => Part)
type How = { by?: 'chains' | 'tm-align'; from?: Where; to?: Where } | { by: 'ligands'; from: Where; to: Where } | { by: 'uniprot' } | { by: 'atoms'; pairs: [Place, Place][] }

structure('1cbr', superpose('1cbs', { by: 'tm-align', from: 'chain A' }, (r) => label(`RMSD ${r.rmsd.toFixed(1)} Å`, 'polymer')))
```

- `from` is here, `to` in the other. Left out: the first polymer chain of each, always passed, so a person's selection never decides. In an assembly the first copy.
- Measured apart from writing: the commands' runs are split into *measure* (from the coordinates as loaded, no step, stoppable, the app not held) and *apply*.
- Each pair is measured once, then ordered by reference and multiplied. The reference's place changed: multiplied again. A cycle is an issue that names both;
  they, and one whose reference failed or found no pairs, stay as loaded. While a new one is measured the old place stays. `superpose` in `then` is refused.

**3. `transform`: MolViewSpec's word and params, and short forms**: `translate([40, 0, 0])`, `rotate('y', 90)`. These turn about the thing's own center; a 3 × 3 `rotation` keeps
MolViewSpec's meaning (the world's origin). Inside `structure` it places all of it, inside `show` or a volume that alone, after the structure's place.
`instances([…])` for copies always comes last.

**4. One place, one matrix.** A structure's place is its superposition, then its transforms in the order written, multiplied into one `transform` node on one cell. What
a person dragged is a cell after it: it stays through updates and goes on from a new place. A follower keeps to the reference's place in the document, not to
where a person dragged it.

**5. The rest of the plugin: three doors, no part for each command.**

| Need | Way |
|---|---|
| it belongs to the picture (a membrane, symmetry axes, an exploded view; a turn onto a membrane) | a part shipped by the extension that has the feature, of either kind |
| it is done once, by a press | `view.plugin`, then `commands.run(id, args)`: typed, undone, listed in `commands.commands` |
| the app's own transform of the state tree, or its own geometry | `definePart({ name, make(ctx, value), toMVS? })`, a part that makes |

`ctx` is `{ run, group, signal, structure }`, bound to the mount's origin, so it has the page's rights and its runs are steps. `make` gives the refs of what it made; they
are kept in the record, removed when the part is no longer written, found again after a session. Without `toMVS` it is named in `lost`.
No `run(id, args)` part: a command does not say how to undo itself. `definePart` goes before `attach`.

**6. Cheap and missing:** `type: 'symmetry_mates' | 'symmetry'` on a source (MolViewSpec has both). `align` and `method` answer with the right word. **Not there:** morphs (no
command), several on one mean.

## Open

- What a slow method does at a mount: *recommended*, it starts by itself, its wait shown, stopped by the next update.
