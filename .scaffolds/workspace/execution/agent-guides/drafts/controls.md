# One control in a page: "just an isovalue slider", "just that color"

<!-- A draft of 2026-12-24, asked for by the author; read once by a fresh reviewer and revised the same day; 1 to 3 built 2026-12-25 (plugin › Values, viewer › Controls alone), the part (4) not. Beside
     cdn-and-call.md (the parts) and struct slice-12's MOUNT (whole panels). -->

## Intent

An app takes one control of the viewer's, tied to one thing in the scene, puts it where it likes and in its look; or draws its own and ties that to
the same value. The author: "e.g. if someone 'just wants an isovalue slider' … or 'just want to change that color'", "and possibly other parts in the
future".

## What is there

- `transactions.field(scene.paramSpec(ref, path, …))` in the plugin (`models/scene.ts:238`, ui's `transactions.ts:467`) gives a value, `onChange`, a
  gesture, busy and failed; a drag is one step. The plugin has all a transaction needs.
- What is missing: a name that lasts, limits, following a thing that is made again, and one key a value.
- In the viewer and to move down: `uniformField` with the switch to a whole theme, `through`, the update command per kind, the level's math (`isoIn`,
  `absoluteOf`, `parseLevel`, `iso-level/units.ts`). `NodeInspector` stays: it is a form's.

## Decision (proposed)

**1. A value, without UI** (`@molstar/struct-plugin`), what every control stands on, ours or the app's:

```ts
const level = plugin.value('density', 'isovalue');
level.value; level.limits; level.status;           // three reactive states; status: 'absent' | 'ready' | 'busy' | 'failed'
level.set(1.5);                                    // one step
input.oninput = () => level.onChange(+input.value); // while it moves
input.onchange = () => level.commit();             // the release: one step for all of it
level.dispose();
```

It spreads on our `Slider` as every field does. A press is a person's (`origin: 'person'`), so a failure is told. It clamps to the limits: the engine
does not refuse an isovalue out of range today. Gone in the middle of a drag, or another session opened: the drag ends without a write, `absent`.

- **The words** are an open typed list (`StructValues`, which an extension augments), about ten in the end: first `isovalue` and `color`, then
  `opacity`, `visible`. An entry finds its node, its field and its limits, so labels, a cut, a slice, a time may bring their own model. No param by its
  path in the first release: that would publish the engine's insides.
- **One key a value**, so two controls agree during a drag: a color always edits the whole `colorTheme`.
- `color` reads `#rrggbb`, undefined under a theme (`message` names it; `colorBy` is its word); by element it is the carbons'. A set replaces the base,
  layers stay; that they cover it is not said yet. Several representations: undefined while they differ, a set writes all in one step. An isovalue is in σ,
  or in `unit`, never in the unit it is stored in: a page's slider would jump as the panel changes it.

**2. Names.** A part's `name` becomes the MolViewSpec node's `ref`; MolViewSpec needs no addition. The document's record has the way (its cells' tags, and
the node they came from): name → tagged cell → its node → that node's cells → the one the word needs, down to a volume's surface. Resolved at each change of
the scene, never kept as a cell; undo and sessions carry it. Outside a document: the tag, the ref a command gave, the label (`Ligand`, `1CBS/Ligand`, `#2/Ligand`), `density` or `map` for the only one. Two of one name, or the name of a
`color` node, is an issue that says what to name. `{ document, ref }` where two documents share a page.

**3. A control, drawn** (`@molstar/struct-viewer/ui`): `ui.control(value, element, { label?, compact? })`; the value's `kind` names its drawing (`Slider`,
`ColorButton`), so no params form and no Scene is loaded with it. Scene's inspector stands on the same values.

**4. A part**: `control('isovalue', { of: 'density', in: '#level', label: 'Density level' })`. For React, `useReactive` reads the states already.

## Who owns the value

The rule wanted: what a person changed stays, until the page says *that value* differently. Built (the MolViewSpec runtime's load.md §7): params are compared by branch (the color, the
size, each param of the type), so the level stays when only the color is said. An app that keeps the number in its own state must take it
from the value too, else an undo is written over by its next render.

## Rejected

- **Exporting the inspector's pieces**: each needs Scene's model, and an internal becomes API.
- **A component for each control**: a list to keep for ever; a word with one drawing serves many.
- **Commands only**: no value, no limits, no drag; each app would write those again.

## Order

1. After MVS-PAGE's fixes: `plugin.value` for the two words on one representation; Scene's level and color moved onto it as the proof; tests for a drag with
   an undo, an opened session, an update and the thing removed in the middle; an example with a plain `<input>`.
2. After struct slice-12's MOUNT: `ui.control`. 3. With the maps' parts, which are of the last group, not PARTS-1: the part.

Settings as values (background, quality): later.
