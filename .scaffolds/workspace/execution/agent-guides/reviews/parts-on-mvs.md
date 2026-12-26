# Review: parts on MolViewSpec ([`drafts/cdn-and-call.md`](../drafts/cdn-and-call.md), third version)

2026-12-24. Only what is new since [`parts.md`](parts.md). **Run**: the real `data.load-mvs` on the headless plugin (`testStructPlugin`), with documents made by the builder, 1CBS, 1CRN, 1TUP and AF-P04637;
the release rules on the workspace's graph with the new package added. **Read**: the code at the places cited; the tree was being edited, so lines may move. No canvas, so nothing about what is
*seen* was run: flashes, label places, the background and drawing time are reasoned. `R` is `packages/struct/mvs/runtime/src`, `P` is `packages/struct/plugin/src`.

**Verdict: the ground is right, the update on it is not ready.** MolViewSpec carries most of what the parts describe, and order between colors is then right by construction. But "a node keeps its
ref from load to load" is true only while nothing is put in front of it, a load removes everything that is not in the document, and Mol\*'s own colors do not survive as one color among others.
SPECS can start now if its M1 is made larger. The parts should wait for that M1, not run beside it.

## Must change

### 1. Refs go by place, so an update rebuilds neighbours (run)

A ref is `hash(parent, transformer) : n`, `n` counted in tree order (`R/load-generic.ts:983-1005`). The node's own `ref` only becomes a tag (`:1012`). What one load did:

| Change to the document | Cells |
|---|---|
| none | nothing |
| one color | the representations updated in place; 5–11 ms, 1TUP included, without drawing |
| a `show` at the end | one component and one representation made |
| a `show` **in front** | both other components replaced, their representations removed and made again |
| a structure behind | the first untouched |
| a structure **in front**, or two swapped | the kept structure goes through download, parse and model again; its file is asked for again |
| the front one of two taken away | the same for the one that stays |

A part that comes and goes in the middle of a list (`open && show(…)`, a function that returns nothing the first time) is the design's normal case. "Else … the runtime changes only the cells that
differ" is true, but the cells that differ are many. A reloaded structure also loses its selection (run: 11 atoms to 0).

**Do**: a key for each node in the loader, from the part's place and value or from `ref`, used in place of `n`. `stringHash`'s output must stay for documents without keys, since refs are in saved sessions (`R/../_spec/load.md` §2).
Test it by the table.

### 2. A load takes away everything it does not hold (run)

`replaceExisting: true` (`R/load.ts:413`) writes a whole tree; the state then deletes every cell not in it. After one color update:

- a component added by command: gone. So is a structure loaded beside, and by the same rule a measurement, a volume, a superposition made by command, all a `script.run` made;
- **the focus breaks**: its surroundings (five cells) are gone, the engine's focus is cleared (`R/load.ts:447`), while the plugin's model still says it is focused. The same `focus.set` then answers
  "Already focused" (`P/features/focus/index.ts:169`) and draws nothing. In a page whose click focuses, one React render with a changed part does this. It is a fault of `data.load-mvs` today, without parts;
- the design's own acting parts are hit: an equal `focus` "is compared by itself" and not run again, so it vanishes at the next color.

**Do**: the page's document owns its cells and no others. A load replaces what the last one made and keeps the rest while its parent is there; the engine's focus is not cleared. This one change also gives the
command languages a place beside a document (below) and most of what `attach` needs. Until then the text must not say that a focus or a `view.plugin` command lasts.

### 3. "Structures first, then the whole" empties the picture at an update (run)

Decision 1 › Updating: "a tree of them alone, then the whole one". Loading the structures alone over a shown picture removed all four representations and components; the whole tree then made them again. On a first mount this
is right; at an update it is a blank between two loads. **Do**: the first pass is the *old* tree with the new structures added, then the whole one. Or one pass, when no part needs a structure that is not there yet.

"A new source loads before the old goes" is not what happens either: the `download` cell is replaced in place, and if it fails the step is rolled back, which puts the old picture back by making it again. Say that, or load beside and then swap.

### 4. Mol\*'s own look does not survive one more color (run and read)

- `molstar_use_default_coloring` with one more `color` beside it: the default is dropped, the layers are `["uniform"]`, and the rest of the cartoon is the layers' white background (`R/load-helpers.ts:772`; the lost layer run, the white read). So "Mol\*'s look, and beside
  adds" fails for `[structure('1cbs'), color('red', 'resi 45-60')]`, the plainest page there is.
- A theme named by `molstar_color_theme_name` does take its place in order, over and under colors and at a place (run: the three layers in order). That answers the review's M2 for order. But a layer's theme does not get its data: only the
  top theme is attached (`packages/graphics/src/theme/theme.ts:67`), and the layered one says so in a warning (`R/components/multilayer-color-theme.ts:164`, seen for `secondary-structure`). pLDDT attaches its scores that way.
- `plddt-confidence` is not in the default plugin: the load answers `struct.mvs.names-missing` and draws a default (run). It comes with `model-archive`, which is not in the packages listed in Decision 5. "An AlphaFold entry's is by confidence" is true only with it.
- A `representation` without a color is **white** (`load-helpers.ts:763`). `show('sticks', 'ligand')` in the draft's `lesson` and `paper` draws white sticks, not colors by element.

**Do**: the layered theme attaches its layers' data. The parts write a theme by name under every representation, never "use default". Say who brings pLDDT.

### 5. `superpose` has no home

It is not in the list of what is written, nor of what acts. By command its transform is removed by the next load (2). **Do**: a `transform` node in the tree, worked out between the two passes. The node exists and loads (run). It wraps the
structure, so all below is made again when it appears or changes: compute it before the first full tree. `toMVS` then has it without a special case.

### 6. The words for a place do not all read (run)

"Text is PyMOL's: 'ligand'". `compileScript('pymol', 'ligand')` throws: "property 'object' not supported, value 'ligand': write organic". `polymer` reads. The table's rows and nearly every example use `'ligand'`.
**Do**: say the order: MolViewSpec's nine words alone first, then PyMOL. Decide what `ligand and chain A` does; today it throws and says `organic`.

Good: `resi 45-60`, `resn REA`, `byres (all within 4 of resn REA)`, `not polymer` all become a component with the right number of atoms, by the selector's MolQL.
`resn RET` gives an empty component and **no issue**: "no such place" is the parts' own work, in M1 or in the core.

### 7. A place is in every copy, and a distance needs one atom

A structure is its first assembly. In one made by symmetry, `{ chain: 'A', residue: 111, atom: 'CA' }` is an atom in each copy, so the draft's rule makes every `distance` there an issue; a label stands once, between the copies
(`textPropsForSelection` goes over all units; read, the fixtures have single copies). `Place` has no word for the copy, MolViewSpec has `instance_id`. The draft's own test, a click out and in again, cannot hold there.
**Do**: `Place` gets `copy` (or carries `instance_id`), and events fill it.

### 8. The background

"No background is the element's own" is not sayable: without a `canvas` node the runtime writes white (`R/camera.ts:173`), and the canvas alone lets a scene file's background win (`packages/struct/viewer/src/page-background.ts`, `showBackground`).
In a dark page the first load would turn the picture white (run without a canvas: the look's background goes from black to white). Each load also resets outline, shadow, occlusion, fog and a turning camera (`R/load.ts:178`) and stops animations (`packages/engine/core/src/state.ts:296`): an app's own look and spin end at each update.
**Do**: into M1: a page's document leaves the canvas alone but for what it names.

### 9. The entry pulls the builder into every page

`export { MVSData, createMVSBuilder } from '@molstar/mvs-builder'` is a static export. The CDN's module has no tree shaking, so the builder (63 kB minified in the draft's own table, with its schemas) is in the *start*, not in the
later chunk, and the "start about 1,080 kB" is not that. **Do**: count it, or give the builder its own file (`molstar/mvs`). Also `MolViewSpec.is` has to know a builder's root without its code: by its shape, not `instanceof`.

### 10. `mount`'s last plain object is two things

`mount('app', { url: 'scene.mvsj' })` and a document's JSON are plain objects, and so are `MountOptions`. **Do**: each spec's `is` is asked before "is it options", and `{ url }` becomes `mvs({ url })` or a text ending in `.mvsj`.

## The first review's must-changes

| | Now |
|---|---|
| M1 the update rule | Answered by one ordered list and a written tree. But for `superpose` (5) and the refs (1) |
| M2 what the commands do | Order, twins and labels alike: no longer apply. Themes: only half (4) |
| M3 one step and neighbours that stay | **Not yet**: one bad node still fails the load and puts everything back (run, `P/features/mvs/load.ts:171`). The draft's M1 names it. Its rollback also makes the good ones again |
| M4 undo, sessions, a person's edits | Coalescing is there to use (`commands/types.ts:135`). Today each update is a step: 39 loads, 39 steps listed. A person's *edits* go by decision; a person's *focus* goes by accident (2) |
| M5 two worlds | Put off with `attach`, said openly. 2 makes it cheaper |
| M6 beside adds | The rule is right; the runtime breaks it for colors (4) |
| M7 no privilege | Said plainly. Fine |
| M8 the first guess | Answered |
| M9 a missing place | Answered in text; the load itself says nothing about an empty one (6) |

## What MolViewSpec carries

| The parts promise | MolViewSpec |
|---|---|
| a place: word, range, list, text, `around` | yes; `around` only as MolQL. A list was right (2 residues, 16 atoms). An empty list is an empty component, not everything (run) |
| ordered colors | yes, per representation: each `color` is repeated under every one |
| a theme among them | order yes, data no (4); by a `custom` key only Mol\* reads |
| opacity | per representation. Not for a place |
| `show(type)` | **eight types** and few options. `custom.molstar_representation_params` adds options, not types: Mol\*'s other representations have no word |
| `label` | one text in one look for all: the `label` node has only `text`, its color is that of the structure's first representation (`R/load.ts:676`). A label's own color is `primitives.label`, a different node with a size in Å |
| `label({ each: 'residue' })` | not sayable: the parts must write a node (or a row) a residue, once the structure is there |
| `distance` | `distance_measurement`; both ends take rows or MolQL; more than one atom is measured from the middle in silence; an empty end draws nothing. The parts must count atoms themselves |
| several structures, one twice | yes (run: one download, two structures) |
| rows | `color_from_uri` with a `data:` address; within the read policy's bound for one |

## The questions asked

**What an update costs.** The camera stays with `camera: 'keep'`. Selection stays while the structure does. The snapshot list is replaced each time. Whether it flashes: not for a color; for 1 and 3 things are removed before others are
made, so probably, on large structures. The whole document is checked and its addresses are asked again at each load: in a hundred color changes that is cheap (9 ms each, run), on a story it is not.

**`toMVS`.** Round-trips by construction for what describes, since the tree *is* the document; it is honest that functions come out as what they gave. Add to `lost`: the default look if it is not written by name; the page's background;
pLDDT and every theme in another viewer; and `lost` or a note for places written as text, which are MolQL and need a reader that knows it (5.x learnt it late).

**The packaging.** The rules allow it (run): an extension with peers, `molstar` depending on it and on each peer, no error; with the peers left out, one error each. If `struct-viewer` came to need the parts, rule 8 (cycles) stops it, since the
extension has it as a dev dependency. It is `version:check` that does, not `check:workspace`. That `molstar` gets run-time dependencies for the first time in v6 is a decision; the draft says it.

**The contract.** `{ id, is, open }` is enough for a *document*: MolViewSpec, parts, someone's own format. It is not enough for a command language:

- `show(values)` is the whole scene again; a command adds. "A new text on an empty scene" loads the files again at each keystroke or render, and nobody is named who empties the scene.
- A command has an answer (a distance, a list, what it did not know) and its issue a line and column. `ViewIssue` has neither.
- "All values of a call belong to one" keeps `chimerax('color red')` out of a page of parts, and the way left, `view.plugin`, is undone by the next update (2).
- `add` on a view of commands: how is it taken back? `script.run` is one undo step, not an owner.

**Do**: ship the contract as internal, with MolViewSpec and parts. For commands do not stretch `show`: a second, small thing, `run(text): Promise<{ output, issues }>` on the view, over the extension's `script.run`, whose cells stay because of 2.
Publish the contract when a second *document* format wants it. A third spec of thirty lines in a test proves the shape, not the need.

## Is it honest that describing parts are MolViewSpec's nodes?

**Mostly, and it is the right claim to aim for.** `structure`, `show`, `color` with a color, `distance` and `background` are nodes written shorter. Not nodes, today: Mol\*'s own look and colors (a table to make, plus `custom`), `label` with a color
or `each` (two other nodes), no background, `superpose` (a matrix we compute), text as a place (MolQL we compile). So say: *"what describes becomes MolViewSpec; what Mol\* adds goes into `custom`, and `toMVS` names it"*. "Their meaning is its spec's" is too
strong while a `show` without a color must not be white.

The recommendation to build on it stands: by commands, each of these would be decided twice.

## The smallest first release worth having

**MolViewSpec alone, well placed in a page**, all from `import … from 'molstar'` and the one script:

- `mount(element, document)`: a builder, JSON or `mvs({ url })`; `view.update(document)`, `ready`, `plugin`, `dispose`; `on('click')` with a `Place`;
- the larger M1: keyed nodes (1), its own cells only (2), the canvas left alone (8), a bad node is an issue, one step for updates that follow each other, the page's origin;
- layers that attach their data (4), which every MolViewSpec document gains from;
- `createMVSBuilder` reachable, and a guide page whose "own simple" is a function of the builder: `paper(s)`.

It gives the author's "expose MolViewSpec easily", is worth it if the parts never come, and is what the parts stand on. "Days" is too short for it: 1 and 2 touch the loader that animated stories run on, with golden files. Plan it as *core*.

**Then the parts**, only: `structure`, `show`, `color`, `label`, `distance`, `focus`, lists, functions. `background`, `mvs(…)`, `view.add` next. The probe can run before either, on types alone: it needs no plugin. Run it first, since it decides if the rest is built.

## Should change

- The table "What each choice weighs" gives the parts "M1, M2, the core". Add 1 to 4, and the table of Mol\*'s look.
- The test "a hundred color updates keep the structure's cells" passes today. Add the ones that do not: a part in front, a structure in front, a focus kept over an update, a component of the app's kept, no moment without representations.
- `data.load-mvs` leaving a dead focus is a bug of today: fix it now, apart from this design.

## Not checked

Anything drawn: flashes, the white background in a dark page, a label between copies, drawing time on a large structure. The sizes. Rows as `data:` through the whole path. Other viewers reading a `toMVS` document. Superposition by command, then a load:
my one try failed for its own reasons, so its loss is by the rule in 2.

## Questions for the author

1. May a page's document leave alone what it did not make (2)? Then a MolViewSpec page can also be changed by commands, but the picture is no longer only what the document says. Recommended: yes for a page, no for a file a person opens.
2. In a structure with symmetry copies, does "residue 111 of chain A" mean every copy or the first? Recommended: every copy for colors and shows, the first for a label or a distance, unless a copy is named.
3. May the first release be MolViewSpec alone, with the parts after the probe?
