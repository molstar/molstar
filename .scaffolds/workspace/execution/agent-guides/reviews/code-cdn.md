# Read of the code: CDN-1 and CALL-1

Run: Chrome (headless) over the built files, `molstar` from a local route; the module and scripts built again into a scratch folder; `tsc` on a page's own calls. "Read" says it was not run.

## High

1. **An element with the id `molstar` breaks the plain script** (`distributions/molstar/src/join-global.ts:45`). `scope.molstar ??= {}` finds the page's element (an id is a window name), so the names go onto the `<div>`: `molstar.focus` and `molstar.translate` are the element's own. `<div id="molstar">`, then `mount('molstar', structure('1cbs', focus('ligand')))`: "Failed to execute 'focus' on 'HTMLElement'". With the classic script after it, `molstar.mount` is gone. Cure: make the object unless `Object.hasOwn(scope, 'molstar')`; a test with the element.
2. **`mountSequence('l', structure('1cbs'))` answers `{ ok: true, issues: [] }`** and shows no sequence of the entry (`packages/seq/viewer/src/mount-sequence.ts:60`, `'kind' in it`; the type, line 16); so does `{ kind: 'whatever' }`. The likeliest guess, and the type (`string | object`) takes it. Cure: refuse a root that is no SeqViewSpec; for a part, the line `mountSequence(el, mount('app', …))`; a narrower `SequenceScene`.
3. **A features list that does nothing says ok** (`packages/struct/viewer/src/mount.ts:215`): `features: [features()]` (not awaited) and `features: [await features()]` (the whole module) mount with `ok: true` and nothing added. Cure: refuse what has no `id`, with the line `const { Tools } = await features()`.
4. **The README's own line does not type check**: `createMount([Parts, MolViewSpec], { features })`: TS2322, `SceneSpec<Part>` is not `SceneSpec<MvsScene | null | undefined>`; `structure(…)` is then refused too. `start.ts` hides it with a cast. Cure: `createMount` generic over the tuple of specs; a type test of the README's lines.

## Medium

5. **5.x, silent: `config: [[PluginConfig.General.PreferWebGl1, true]]`.** The item is gone (`.changelogs/v6/migration.md:1561` says so), the key is `undefined`, the viewer opens on WebGPU. The draft's table asks for it; only the option was built. Cure: keep the item, read as `webgl1` in `apps/viewer/src/plugin-spec.ts`.
6. **5.x: `plugin.canvas3d.webgl` is gone on every backend**, `graphicsBackend: 'webgl2'` included. The draft tells such a page to say `'webgl2'`: that does not help. The migration page (`start/migrating-from-v5.md`) has no line. Cure: a line there (`canvas3d.graphics`), the draft mended; or a getter on WebGL.
7. **The smoke check of `preferWebgl1` cannot fail** (`smoke/pages/check.mjs:137`): `!canvas3d.webgl?.isWebGL2` is true always, by 6. The option itself works (the canvas gives a `webgl` context). Cure: ask the canvas, `getContext('webgl')`.
8. **A view given to `molstar-seq.js`** gets "A sequence is its letters, or a SeqViewSpec". Cure: name `mountSequence` of `molstar-view.js`.

## Low

9. `createMount(Parts)`: "e.some is not a function"; `createMount(['Parts'])`: "e.is is not a function"; `{ features: features }`: "function is not iterable". Cure: check both arguments, with the line.
10. The plain script answers for `Viewer`, `createView` and `panels`; `molstar.PluginExtensions.mvs`, `molstar.lib…` and `createViewer` give a bare TypeError. Cure: placeholders for 5.x's object names, too.
11. `<script src="…/npm/molstar@6…">` with no path should get `main`, a module with `@molstar/…` imports (read; the CDN not asked). Cure: `jsdelivr` and `unpkg` fields naming `molstar-view.global.js`.
12. Numbers: the draft's 425 kB for `molstar-seq.js` is now 582 (budget 600: 3% left).

## Holds

No cycle among static imports in the module's files (352 with the sequence's) or in `build/esm`; no import of a missing file. Both scripts, twice each, alternating: one global with both sets of names (Mediabunny says it was loaded twice). Module by import map beside the script: both work, a part of one is taken by the other's `mount`. Sizes built: 1,685, 582 and 2,987 kB, inside the budgets. The script's names are the module's but `panels`, and it says so. `Viewer.create`'s options of 5.14.0 are all still there, as are `Viewer`'s methods. Six of the seven `examples/mvs` files are 5.14.0's bytes, `1h9t_domains.json` the same data formatted anew.

## Not checked

The smoke run itself, a real CDN, Firefox and Safari, a bundler over `import 'molstar'`, two different versions of the script on one page.

# Second read: 1 to 4 again, and SEQ-MOUNT

Run in headless Chrome on the module, both scripts and `molstar-seq.js` built again in a scratch folder. **1, 2 and 3 are cured** (an element with the id `molstar`, a part to `mountSequence`, a list not awaited or a whole module; also lists still to come, `null`, a function, a rejected import), and so are 8, 9 and 10. **4 is cured by its types**: the README's lines and the wrong ones (`readme-lines.ts`) check as they say; `typecheck:test` itself fails now, on four errors elsewhere (`features/look/theme-commands.ts` three, `engine/core/src/state/transforms/data/fetch.ts:177` one).

1. **High: two sequences of one view: one of them is dead**, and both answer `ok: true`. A plugin has one Seq\* viewer and each `mountCanvas` takes it over (`packages/struct/viewer/src/views/sequence/band-view.ts`, `mountBand`; `mount-sequence.ts`).
   - Mounted together, the first stays blank for good, also after the second is disposed.
   - Mounted later, the second draws; the first keeps its old picture and follows neither a new width nor a new entry.
   - The first disposed: the second no longer follows the view (1tup asked for, 1cbs's letters stay).
   - Cure: refuse the second while one is there, as `mount` does (`struct.mount.taken`), or end the first in words; then a real one each, if wanted.
2. **Medium: an emptied view keeps its letters.** `view.update([])`: nothing in the picture, `models.sequence.structure` is undefined, 1cbs's band is still drawn. The viewer hides its pane by `sequenceBandShown`; the band alone does not ask it. Cure: `mountSequence` follows `sequenceBandShown`.
3. **Medium: `ok: true` with nothing shown.** Of a view whose load failed (`structure('9zzz')`: `view.ready` says no, the sequence yes); of `{ kind: 'spec' }`, one with an unknown kind, one with `letters: 5`. `SequenceResult.ok` says "all of it is shown". Cure: of a view, wait for `view.ready` and say `no-sequence-shown`; of a spec, count what was left out of it, whatever its severity, and an empty one, as not shown.
4. **Low: words.** An empty text, `MP..NF` and a spec as JSON text all get "not a file's title line, names or marks". Cure: say "empty"; name the mark; for a text that starts with `{`, `JSON.parse` it first.
5. **Low:** two calls on one element stack two sequences, where `mount` refuses the second.

Holds: spaces, line ends, `-`, `*`, lower case, 30,000 letters; a FASTA title refused; updates of which the last wins; an update to an id, to nothing or to a view refused; disposed at once, twice, after; the view disposed first, or the sequence; a view already disposed; mounted again in the same element; another entry; an element hidden, of no size or not in the page; the classic global beside it. The build refuses a cycle of static imports (read).

# Third read: the five of `mountSequence`

Run in headless Chrome on the module, the script and `molstar-seq.js` built again in a scratch folder. **1, 4 and 5 are cured; 2 and 3 are for a view, and not for an update to a spec with nothing in it** (1 below).

1. **Medium: an update to an empty spec keeps the old letters, and says "Nothing is shown".** `mountSequence('l', 'MPNFSGNWK')`, then `update` to a spec with no view, or with an unknown kind alone: `ok: false`, `seq.mount.empty`, and the letters, their colors and legend are still there, also after a new width. As the first thing mounted it is blank, as it says. Cure: clear the picture (`packages/seq/viewer/src/mount-sequence.ts`, `show`), or say that the one before is still shown.
2. **Low: the refusal goes one way.** A sequence into a scene's element is refused; a scene into a sequence's is not: `mount('l', …)` puts its canvas under the letters. After the sequence is disposed, a new one there is refused for the scene. Cure: `mount` asks for the same mark.
3. **Low: words.** A second call with the same view on the same element says "in another element". `molstar-seq.js` given a number: "Cannot use 'in' operator to search for 'ready' in 5". Its `not-a-sequence` names `createSeqSpec()`, which neither `molstar-seq.js` nor `molstar-view.js` exports.

Holds:

- Two of one view, in the same tick and later: refused, the second element stays empty, and the first follows a new entry and a new width. The first disposed, the second mounted: it draws and follows; disposing the first again leaves it alive. The view disposed: both elements are free.
- A view emptied and filled twice, and four updates in one tick: the band goes and comes with it. Disposed first, it does not come back.
- A failed load: the view's words and `no-sequence-shown`; a good update then draws it. A view of an ion alone: `no-sequence-shown`. A mount without the feature: `no-sequence`, and the element is free after `dispose()`.
- Specs: an unknown kind, param, alphabet or layer type, a reference to nothing, a missing id, `letters: 5`: each not ok, in words, what can be drawn drawn.
- One element: a second call refused in the same tick, after loading, and across the module, `molstar-seq.js` and the script; free after `dispose()`, also when disposed before it loaded; an old `dispose()` called again does not free the new one's.

`ready` of a view that never gets a scene waits with `view.ready`, and answers when one comes.

# Types, reference and map beside the module

Read from a copy of `distributions/molstar/build/view`, which is what the scripts make now, byte for byte. 131 scenes run in headless Chrome and through the README's `tsconfig`, then the plugin, every command's arguments, the roll-up and the checks.

1. **High: the reference's "A target is a text or a place, as in a part" is false.** `representation.color` and `focus.set` with `{ chain: 'A', residue: 45 }`, `{ auth_asym_id, … }`, `{ around, radius }`, MolQL or a list: "is not a target: give text, or { select }…". Only text works; places are read in a `definePart`'s own `run` alone. A click's `e.at` given to `focus.set` fails so. Cure: read places there too (better: the same words everywhere), or say "a text". Source: `scripts/view-reference.mjs`, `viewReference`; `packages/struct/plugin/src/selection/reader.ts:579`.
2. **High: the words an agent needs most are listed nowhere.** The reference's "Words of a place" has PyMOL's table only. `ligand`, `water`, `protein`, `helix` and `sheet` work, and `ion`, `branched` and `lipid` are read; none is in the list. Cure: add Mol\*'s own words from where the reader has them, and name the common ones on `Where`.
3. **Medium: other closed lists are missing** from both files. The page knows each, and says some only in an error.
   - Color themes: `chain-id` alone is shown. The part's error lists all, the command's ("No color theme 'zz'") none.
   - Sources: `afdb`, `model-archive`, `pdb`, `pdb-ihm`, `pubchem`, `swissmodel`.
   - Formats: "`mmcif`, `bcif`, `pdb`, …"; the error adds `pdbqt`, `gro`, `xyz`, `mol`, `sdf`, `mol2`.
   - Command values: the reference gives arguments' names and never their values (`size`, `look`, `kind`, `unit`, `tone`). `representation.set` takes `ball-and-stick` where `show` takes `ball_and_stick`, and does not know `sticks`; its error lists nothing.
   - `trajectory.set-frame` and `structure.set-model` count from 0, unsaid; for `frame: 1` the error says "no frame 2", for `model: 1` "no model 1".
   - Cure: print each argument's type where it is a short union, and the lists once.
4. **Medium: right lines that get an error**, where the README says "It says nothing of a page that is right".
   - `definePart({ name, make: async (ctx, radius) => … })`, then `box(4)`: "'number' is not assignable to 'void'". It is the doc comment's own example, and it works in the page. Cure: `V = any`.
   - `superpose((r) => label(r.text, 'polymer'))`: the page takes it. Cure: an overload.
   - A value held in a `const` first: `const opts = { entry: '1cbs', type: 'model' }`, `const from = [0, 0, 1]`, `show(kinds[0], …)`. TypeScript widens them. Cure: a line in the README on `/** @type {const} */`.
   - `/** @type {import('./molstar-view.js').View} */` for what `mount` gives: `View`'s default is a MolViewSpec's alone.
   - The page's own hint `const { DefaultStructPluginSpec } = await features()` works and is an error in the types; the reference says npm only.
5. **Medium: the reference leaves four commands' arguments out in silence**: `settings.set` (`area`, `values`), `settings.get` (`area`), `storage.forget` (`store`, `id`), `storage.clear` (`confirm`). They are not in the typed table, and `argumentsOf` answers ''. It has three that the commands refuse: `encoding` of `data.load-entry`, `signal` of `export.image`, `detail` of `data.load-volume`. Compared by running all 285 with an unknown argument: 245 answer with their list, the other 40 take none, and the reference gives none. Cure: fail on a command with no row, and compare with the runtime's own list.
6. **Low: what the page refuses and a type could say.** `structure({ data: 'text' })` with no `format`; a structure in a structure; `{ chain, label_seq_id }` mixed; `residue` with `residues`; a word with both `select` and `value`; `transform({})`; `focus`'s `from` with a `radius` over 0; `surface_type` for sticks; `update` of a view of parts to a document. The first two are worth it. No line passes as shown when it is not: each gets a sentence.
7. **Low: the roll-up drops two things in silence**, against its own header: `declare global { … }` in a file it reads (taken for a declaration named `global`), and a `declare module` in a file reached only by `import './side.js'`.
8. **Low: what the checks do not see.** An optional field gone stale (`timeoutMs`, `hint`, the panels' `theme`, a control's `compact`, each renamed): the agreement passes, as optional fields do. In the map, an option of another call (`structure({ entry, opacity })`) and a method of another thing (`view.mount()`): it asks only that the word is somewhere in the types. A new command in an area left off (`camera.fresh`) comes in silence.

## Holds

- `view.plugin`: `commands.run`, `value`, `on`, `settle`, `dispose` and `SceneValue` are as typed. So are a click and a hover, `StructureInfo`, `Superposed`, a word's residue, `toMVS`, `ready` and `describe`. Wrong mount options are refused by name.
- The first file alone was enough for a page with a click, a wait, an update and a dispose. Units (Å, degrees, turns a second) are said where they matter, but `opacity` (0 to 1) and `size_factor` (1 as it is) have no line.
- Roll-up, right: overloads, a class with private fields and accessors, a function with its namespace, a re-export under another name, generic defaults, `infer`, shadowed names, merged interfaces, a type and a value of one name, enums, `asserts`. It fails loudly at a clash, a default export or import, `import =`, two in one `const`, an unknown global, a `declare module` in a reached file.
- Checks that fail as they should: an export missing or gone, the budget, a member renamed, a result or an option of another type, a panel's id, a name not declared, the README's `tsconfig` and page. Map: a call, command, feature, package, a name in a package, an unknown option, a stale `Left`.
- The README's `tsconfig` in an empty folder: `page.js` from another host and version, the script's `molstar.…`, `molstar-seq.js`, JSDoc types and `if (!e.at) return`.
- A `.html` in `files` is refused loudly ("unsupported extension"); in an `include` it is skipped with exit 0. The README asks for a `page.js` and does not say that a `.html` is not read: one clause would do.
- The reference reads well as text; only the type of `panels` is one line of 797 characters.

Not checked: `npx` and `curl` themselves (the repository's TypeScript was run), an editor, the `curl` line on Windows.

# Types, reference and map: 1, 3 and 4 again

On a folder built anew in scratch (its types and reference are the repository's of 14:05, byte for byte). The smoke's pages (`smoke/pages/check.mjs`) all pass on it, run once.

**1 is cured, but for one sentence. 3 is cured, but for one list. 4 is cured.**

1. **Medium: a list over two structures is colored, and the answer is of something else.** `representation.color` with `[{ chain: 'A', residue: 111, structure: '1CBS' }, { chain: 'A', residue: 120, structure: '1TUP' }]` answers "Colored Nothing selected"; with residue 45 selected, "Colored GLN 45 A (9 atoms)". `packages/struct/plugin/src/features/look/layers.ts` (`const sel = t.per ? … models.selection`) takes every `per` for the live selection, and a list is `per` now. The step's own words are right. Cure: ask whether the target is the selection.
2. **Medium: `Formats` is not whole.** The reference has 14 for `data.load-data`, `data.load-files` and `data.load-url`. The command knows about 40 by its own error: `pdbqt`, `xyz`, `mol`, `sdf`, `mol2`, `ccp4`, `cube`, `dx`, `xtc`, `dcd` and more are missing. It refuses `zip` and `gzip`, which are listed, for `data.load-data`.
3. **Medium: a mount of one's own loses the confidence colors.** `show('cartoon', { color: { theme: 'plddt-confidence' } })` is read by `mount`, and refused ("no color theme") by the README's `createMount([Parts, MolViewSpec], { features: [Tools, Measurement] })`: the extension `ModelArchive` is in `mount` alone. The list of themes does not say it, and the map says an AlphaFold DB entry "is colored by it". Not tried on such an entry. Cure: have it in `Parts`' own spec, or export it and say so.
4. **Low: the gate for queries that might never end does not look into a where.** `commandQueryProblem` and `emptyRefusedQueries` (`security/queries.ts`) read a text under `target`, `query` and `expression`, not one under `around`, in a list, or a list in a list. Nothing reaches it today, as below. Cure: read them too, before something does.
5. **Low: words.** A list that holds itself, or 20,000 `around` in one another: "Maximum call stack size exceeded". `[]` is "nothing", and some commands keep it with `ok: true`. `structure({ data: 'x', format: 'gro' })`, and `mol2`: "Not shown: Invalid array length".
6. **Low: the README on `.html`** says that one named in `files` "is passed over without a word". It is an error there (TS6054); only in `include` is it silent.

## A command's target

13 commands of 10 areas (`representation.color`, `.set` and `.wiggle`, `focus.set`, `highlight.mark`, `hover.set`, `selection.set`, `component.add`, `measurement.add-label`, `clipping.add`, `camera.frame`, `structure.apply-preset` and `.bounding-box`), each with 22 targets.

- Taken by all: a click's `at`, its `component`, `{ around, radius }` of a place, MolQL, a list over two structures, a list in a list, `{ structure }` alone. `measurement.add-distance` takes two `at`, and `contents.set-visibility` a place.
- Refused by all, with the line to write: keys of both kinds, author's and file's names mixed, neither, empty, a number, a function, a promise, a `Target` in a list, `{ select: 'ligand' }`, no `radius` or one below 0, a structure that is not there.
- `undefined` is as before what a command does with no target: the selection for `focus.set` (refused when there is none), everything for `camera.frame` and `clipping.add`. So a click on nothing given on as it is cuts everything.
- Undo and redo name the step ("Undid Color within 5 Å of residue 200 of chain A gold"). A `<b>` and a direction mark in a chain's name stay text; a long one is cut.
- A session saved with a component around a place, one over two structures and two named selections opens with all of them, and their names.
- A link gives texts only, and JSON as text is read as PyMOL and refused. A session edited by hand to hold a where, with a pattern that might never end or without: opened, and refused when it is used ("its select is one of…"). The same pattern as a `query` is emptied, as before.

## Lists, against what the code takes

- Color themes, 31: whole. The code's error adds only `mvs-annotation`, `mvs-multilayer` and `mvs-split-uniform`, which a document makes. In `mount` both confidence themes are read.
- Representations, 18: each shown, and the parts' nine names too.
- `size` of `export.image`, 5, and easings, 19: whole, each run.
- Levels, 19: whole; eight are of volumes, shapes and particle lists, and a structure refuses them in words. The list does not say which.
- Sources and formats of `structure`: the same as in its errors.
- `Formats` of the commands: 2 above.

## Right and wrong lines

The 131 scenes of before and 26 new ones, and a page of 40 lines. `definePart` with a value and without, `superpose((r) => …)`, a `from` held first, `ball-and-stick`, a JSDoc `View` and `DefaultStructPluginSpec` pass now. Text with no `format`, a structure in a structure (in a list too) and `translate([1, 'x'])` are errors now. All the wrong lines of before are still caught but `translate([4, 0])`, given up for `const from`; the page says that one.

**`/** @type {const} */` stays needed**, for options with a word in them (`type`, `surface_type`, `show(kinds[0])`). A type that takes a plain `string` and still refuses a wrong literal can be written (`type: T & (string extends T ? T : Kinds)`), and was tried: `show('cartoons')` then says "not assignable to parameter of type 'never'", which names no word to write, and `type: undefined` becomes an error. The README's line is the better trade. A type said once does it too, and finds a slip where the options stand: `/** @type {import('./molstar-view.js').ShowOptions} */ const options = …`.

## The 19 commands with no typed row

- `structure.apply-preset.*` (11) and `structure.apply-style.*` (3): what an agent wants of them is `structure.apply-preset` with `{ preset: 'atomic-detail' }`, and `structure.apply-style` with `{ style: 'illustrative' }` (feature `LookMenu`). Leave the 14 lines out, and give `preset` its values on the typed one, which says none now. In a plain `mount` it takes `auto`, `empty`, `atomic-detail`, `polymer-cartoon` and `polymer-and-ligand`; the other six need more features, and "No preset 'illustrative'" does not say which.
- `settings.get`, `settings.set`, `storage.list`, `storage.forget`, `storage.clear`: a viewer's own, not a page's. For a look a page writes `background()`, `look.set` or `canvas.set`; for what it keeps, `session.save`. No type is needed.
