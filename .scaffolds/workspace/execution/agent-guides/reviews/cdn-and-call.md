# Review: `drafts/cdn-and-call.md`

2026-12-24. Read: the code at the places cited, the drafts beside it, the published 5.14.0 and `v5.14.0`'s sources, jsDelivr's and unpkg's answers,
`mol-view-spec` and `mol-view-stories` on GitHub. Computed: gzip sizes of the builds on disk. Nothing was run in a browser; what is reasoned and not seen says so.

**Verdict**: the split (5.x's files untouched, a new call beside them) stands. The call as typed is not ready: its own React code cannot use its languages, two of the ten
requests below cannot be written, an object changed in place is not seen, and the way out it names (`view.plugin`) lacks the features. Fifteen changes are required.

## 1. The claims, checked

| Claim | Found |
|---|---|
| 27 files in 5.14.0's `build/`, v6 lacks the four maps | True. |
| Sizes | True: classic 2,031 kB against 1,512, stories 1,736 against 1,121; `struct-canvas` starts at 1,075, whole 1,641. |
| "no dependencies … (as 5.14.0; read)" | **Wrong for dependencies**: 5.14.0 has 17. Right for no `exports`, no `main`. |
| Options, methods, extension ids kept | True by comparison with `v5.14.0`: only `preferWebgl1` and `mp4-export` are gone. The names of the CSS classes are the same too. |
| `mp4-export` or an unknown id: no viewer | True by reading (`plugin-spec.ts:65`, `context.ts:873`). |
| **"registering a transformer twice throws" (`transformer.ts:238`)** | **Wrong.** That line warns, outside production only, and then replaces. A second script also has its own registry, so nothing collides. The conclusion stands for another reason (contradiction 1). |
| A layer is "broken for PyMOL's text and addresses" | **Out of date**: `layers.ts` in the working tree now holds a compiled target (`heldSelect`). |
| No `new Function`, no WebAssembly | True of the built files read (`struct-canvas`, the classic script). |
| "Styles are adopted sheets", so a policy does not touch them | **Contradicted by the design's own height rule**: `element.ts` writes a `<style>` element (`elementDefaults`), which `style-src` does block. |
| `@6` and chunks | True on jsDelivr: a range is served in place, 7 days in the browser, 12 hours at the edge. On unpkg a range redirects to the exact version, so its chunks fit. |
| The script is good "under one hash and with `@6`" | **The two exclude each other**: the next 6.x changes the bytes and the page stops. |
| `examples/mvs/1cbs.mvsj` on `master` is 404 | True; `data/examples/mvs/` answers 200. A code search finds 23 files with the old address, `molstar.github.io`'s stories viewer among them. |
| `mol-view-spec` loads `@latest` | True, and wider than the tests listed: `landing/index.html`, `integration.md`, and the Python package, where `molstar_version` is `"latest"` by default. |
| `mol-view-stories` loads `@latest` | **No**: its library pins the version it was built with, its command line 5.8.0. It is exposed another way: its library and web app import `molstar/lib/…` from npm. |
| struct-viewer cannot use the languages without a cycle | True by the repository's rule (peers count); the peer itself is optional. |
| `theme: 'plddt-confidence'` in the type's comment | **Not in the composition described**: it is `@molstar/model-archive-extension`'s. |
| What is left out "is reached by `view.plugin`" | **Wrong**: Decision 4 itself says the plain view leaves out measuring, superposing and volumes. |

## 2. Ten requests, written from the design alone

```js
// 1. AlphaFold, own scores: works
createView('app', { structure: { entry: 'AF-P04637-F1', colors: [{ rows: scores }] } });
//    "by confidence": all components written again only to give `theme`, which is not composed
// 2. Two structures superposed: impossible. `structure: ['1cbs', '1cbr']` loads both where their files put them
// 3. A ligand's site with labels: the site works, labels are impossible
createView('app', { structure: { entry: '1cbs', components: [
  { selector: 'polymer', type: 'cartoon' }, { selector: 'ligand', type: 'ball_and_stick' },
  { selector: 'byres (polymer within 5 of organic)', type: 'ball_and_stick' } ] }, focus: 'ligand' });
// 4. A click fills a table: example 4 works. Is `residue` the residue or the atom clicked? (M5)
// 5. A sequence alone
createView('app', { sequence: 'MPNFSGNWK' });
// 6. A sequence linked: works. How 400 px are shared between the two is not said
createView('app', { structure: '1cbs', sequence: true });
// 7. React, a changing id: Decision 3 works, until the spec has `language` or `extensions`: throws (M1)
<Structure spec={{ structure: id, language: 'pymol' }} />
// 8. Vue: runs and changes nothing after the first time (M2)
const spec = reactive({ structure: '1cbs' });
onMounted(() => { view = createView(el.value, spec); });
watch(spec, (s) => view.update(s), { deep: true });
// 9. Values arriving late: colors the structure and takes the click handler away (M3)
const v = createView('app', { structure: '1cbs', onClick });
v.update({ structure: { entry: '1cbs', colors: [{ rows: await load() }] } });
// 10. Offline: the script beside the page, the file's text in the page. Text works; BinaryCIF as base64 has no way in
molstarView.createView('app', { structure: { data: text, format: 'mmcif' } });
```

**What an agent that never read the design would write** (my own habits, not a measurement; TASKS measures):

| Request | The guess | Against the design |
|---|---|---|
| any, from a script | `molstar.Viewer.create('app', { layoutShowControls: false }).then(v => v.loadPdb('1cbs'))` | runs, on the classic viewer: the real rival of the new call |
| any, from npm | `import { … } from 'molstar'`, or `'molstar/lib/mol-plugin-ui'` | neither resolves in v6; nothing says where to go |
| 1 | `{ structure: 'P04637', source: 'alphafold' }`, `color: 'plddt'` | a bare UniProt id goes to the PDB; the word is `afdb` |
| 3, 4 | `{ chain: 'A', resi: 45 }`, `labels: [{ …, text }]` | refused; missing |
| a style | `representation: { type: 'cartoon', color: 'red' }` | `components[].type` |
| 9 | `view.update({ colors })` | an unknown field at the top: throws |
| an event | `e.residue.chain`, `e.chain` | `e.residue.auth_asym_id` |

`structure`, `sequence`, `focus`, `onClick` and `update` are guessed. `components[].type`, `colors[].rows` and `molstarView` are not.

**The vocabulary.** The fields are MolViewSpec's; three places are not. There `type`, `color` and `opacity` belong to a *representation*, not a component. The
file's own coordinates are `type: 'model'`, not `assembly_id: 'model'`, which is an assembly's name. An annotation's `field_name` defaults to `'color'`, here to `'value'`.

**The package.** A new one is right: the cycle is real, and neither other name fits. `createStructCanvas` resolves late and takes loads, not a state; the element is the whole viewer and
is made again when its spec changes. Both stay underneath. But `@molstar/view` is a name nobody guesses: `import … from 'molstar'` must reach it (M8).

## 3. Pages of 5.x, and the day v6 is `latest`

- **How many**: 5.14.0 took 1,400 to 2,700 requests a day in its first full week, of about 14,000 for the package. So roughly one in seven follows `@latest`, `@5` or the newest number; the rest is pinned and
  meets nothing. An estimate: jsDelivr does not publish the tags asked for.
- **The way back is not in the design**: `molstar@5` answers today. It should be the first line of the migration page and of the release notes, before any option.
- **npm is the larger break and has no row.** "At most 36 requests a file" is the CDN's count. npm has 510,000 downloads a month and there `lib/` is the package. The range `^5` is safe; a fresh
  `npm install molstar`, which is what an agent does, gets a package without one path it knows.
- **Mixed files**: script and style sheet are cached apart, so for up to a week a page can hold one of each version. The class names agree, so it should do no harm; it belongs in the smoke run, both ways.
- **WebGPU by default** changes pages that read `plugin.canvas3d.webgl` or pick synchronously. The author decided it, and it stays; `@latest` pages are the ones that cannot have been tested. The weeks on `next` are a gate, not a courtesy.
- **One script for both APIs**: possible, not better. Every page on `molstar.js` would also download Struct\* and Seq\*, on top of the 34 % it already gains, and no 5.x page asked for them. But the reason given ("2 MB for who
  wants 1.1") does not hold for the plain script, which is about 2 MB itself. Two files, **one global** (S1).

## 4. Findings

### Must change

**M1. The React code forbids Decision 4.** It makes the view with `{}`, and `language` and `extensions` are read when the view is made; by `update`, `language` throws. The same `{}` leaves `view.plugin` resolved to `undefined` before any structure comes.
*Change*: the view is made at the first spec that has a structure, a sequence or a `script`. Until then every field may come by `update`. After that a changed `language` or `extensions` makes the view again, with a console line, never a throw. `view.plugin` resolves when there is one, or on `dispose` with `undefined`.

**M2. A spec changed in place is not seen.** Vue's `reactive`, Svelte's `$state` and plain code pass the same object again; held by reference, it equals itself. "`rows` by identity, then by value" has the same fault: rows pushed into the same array are skipped.
*Change*: "The view keeps a copy of what it was given: plain data copied, functions and bytes by reference. Nothing is skipped by identity but bytes; new bytes are a new array." A test each for a changed object, pushed rows, a Vue and a Svelte proxy.

**M3. `update` with less takes the handlers away.** Example 2 and request 9 teach `update({ structure })`; by the rule "a field left out goes back to its default" `onClick` is gone, in silence.
*Change*: data left out goes to its default. Functions, `language` and `extensions` left out stay; given as `undefined` they go. `view.spec` gives the last spec, so a change is `view.update({ ...view.spec, focus })`.

**M4. The way out has no features behind it.** Superposing, labels, measuring and volumes are "reached by `view.plugin`", whose composition has none of them.
*Change*: compose the features whose commands load lazily, always. Superposition is so already (`lazyCommands`); measure what each adds to the start. If the start stays under its bound, `FullStructPluginSpec` with lazy canvas parts is the one composition, and "read when the view is made" goes for `language`. The figure "350–500 kB more" is an estimate: measure it before Gate 1.

**M5. An event's `residue` may be an atom.** "All of the names above that are known" includes `label_atom_id` and `type_symbol`, so `v.focus(residue)` would focus one atom, and a table's row would color one.
*Change*: `residue` has chain, number, insertion code (`''` where there is none), name, entity and `instance_id`, never atom names. A second field, `atom`, has the atom's.

**M6. A residue does not say which structure.** The event has `structure` beside it, a `Selector` has no place for it, so with two structures "a residue is looked for in both": click one, focus two.
*Change*: `structure_ref?: string` on `Residue`, MolViewSpec's word on primitive positions; events fill it when more than one structure is shown. `ViewEvent.structure` goes.

**M7. Labels and superposition are first-version requests.** Two of the ten; "show the binding site with labels" is a common figure.
*Change*: `labels?: { selector, text? }[]` on `StructureSpec` (default text: the residue's name and number) and `superpose_onto?: string`, another structure's `ref`, by chains. Both by commands that exist (`measurement.add-label`, `superposition.by-chains`), fetched on first use.

**M8. `import 'molstar'` must work.** The name agents know leads nowhere in v6.
*Change*: in `distributions/molstar/package.json`: `main`, `module` and `types` to the module build with its declarations; `unpkg` and `jsdelivr` to the **script**. Not the module there: served at `/npm/molstar@6`, its relative chunks would resolve one folder too high. No `exports`, so no path is lost. The bare address is 404 today, so no page changes. The README's first screen: the call, then "`molstar/lib/…` is `@molstar/…` now", with the table.

**M9. Coloring by a property is only reachable by writing every component again**, and confidence, AlphaFold's first wish, not at all.
*Change*: `ColorSpec` gains `{ theme: string; selector?: Selector }`. `@molstar/model-archive-extension`'s lazy stub is composed, and a structure from `afdb` is colored by pLDDT unless told otherwise. `source` also reads `alphafold`. A UniProt id without a source fails with the line to write.

**M10. The order of `run`, `focus` and `update` is not defined.** Agents call them one after the other, not awaited: `createView('app', { structure: '1cbs', language: 'pymol' }); view.run('color red, resi 45')`.
*Change*: one queue a view. `run`, `focus`, `highlight` and `select` wait for the update before them; an update skipped as superseded drops none of them. All return `Promise<ViewResult>`: a selection that does not read has nowhere to be said while `focus` returns `void`.

**M11. Who owns the scene after a script.** `delete 1cbs` takes a structure the spec still names; `fetch` adds one it does not. The next render, the same spec by value, does nothing. A changed `script` is not specified either.
*Change*: "`script` runs once, when the view is made; a changed one is an error that names `run`. What a script loaded is never touched by `update`. A structure of the spec that is gone is loaded again only when its own entry changes."

**M12. Two views in one element.** A notebook cell run twice, hot reload, a remount: `dispose` is not awaited, so the old canvas goes while the new one arrives. The microtask covers StrictMode's immediate pair only.
*Change*: a queue an element (a `WeakMap`), as `<struct-viewer>` has. A second `createView` on an element with a live view disposes the first and says so in the console.

**M13. A page from the CDN cannot ask what is on.** ASK-TASKS judges by `whatIsOn`, an entry of an npm package; this design exports "nothing else".
*Change*: `view.whatIsOn(options?)` and `view.whatThereIs(options?)`, promises of text, their code a lazy chunk (inside, in the script). They answer for the sequence too.

**M14. Specs from outside are not spoken of.** Everything runs as `host`, the freest origin with a person's own (`plugin/_spec/security.md` › Origins). A page that builds a spec from its address, a share link or a server's answer gives a stranger that trust: reads into the private network, a whole script.
*Change*: `createView(element, spec, { origin: 'url' })` runs loads, `script` and `run` under that origin; `extensions` stay code only. One paragraph in the docs. State that `text`, `label` and `letters` are always text, never HTML or Markdown, with a test; `sequence.spec` is a document of its own and may hold links.

**M15. `{ chain, resi }` refused is the wrong default** (question 4). The reason is that a number without its numbering is a guess. But `'chain A and resi 45'` is accepted and means the authors' numbers, and LANGUAGES gives `value(at)` as `at.chain`, `at.resi`, `at.resn`, `at.ins`. The object is no less certain than the text, and it is 3Dmol's and NGL-like code's commonest form.
*Change*: read `chain`, `resi` (a number or `'45-60'`), `resn`, `name` as PyMOL's words in an object, by the authors' numbers. Mixed with MolViewSpec's names in one object: an error. Events and docs keep MolViewSpec's names. If the author keeps the refusal, LANGUAGES' `at` must change its names.

### Should change

**S1. One global, `molstar`.** `molstarView` is never guessed, and a `molstar.createView` that is `undefined` teaches nothing. Each build ends by adding to what `molstar` already holds instead of replacing it, so both orders work. Where only one file is loaded, the other's entry (`Viewer`, `createView`) is a getter that throws which file to load. To be tried: the classic build's `var` in both orders.

**S2. `representations` in place of `components`**: `{ selector, type, color, opacity, theme }` is a representation with its selector. MolViewSpec's own options for a type (`size_factor`, `surface_type`, `ignore_hydrogens`) pass through under its names.

**S3. `type: 'model' | 'assembly'`** on `StructureSpec`, as MolViewSpec's `structure`; `assembly_id` only names an assembly.

**S4. Types derived, not typed again.** `Residue`, the palettes, `type` and `format` are taken from `@molstar/mvs-builder`'s types, or a type test holds them equal. Else they drift at the first new representation.

**S5. The height.** Set by an adopted sheet, or by `element.style.minHeight` taken back on `dispose`; no `<style>`. And only where the measured height is 0.

**S6. Hash or range, not both.** "With `integrity`: the exact version and `crossorigin="anonymous"`. With `@6`: no hash." The rejected-loader paragraph loses "one hash and `@6`" as a pair.

**S7. `data` and base64.** Bytes in a page without a server come as base64: `data.load-data` reads it with `binary: true`. Add `encoding?: 'base64'`, or say `Uint8Array.fromBase64` in the example. Text given with `format: 'bcif'` must say so.

**S8. `ref`s that collide.** The same entry twice in a list has one default `ref`. The second is `1cbs (2)`, as the Scene names it, or an error: say which.

**S9. The sequence with a structure**: which chain is shown first, the band's height, what happens under 300 px and on a phone. Today "above it" is all.

**S10. The full viewer is one step away and is not mentioned.** "With controls" is the next request. Say where it leads: `createStructViewerHost`, `<struct-viewer>`. No `controls` option.

**S11. `run`'s result** needs `output` (what `print` and an alignment's RMSD said) and each issue its `line`, `column` and `missing` (LANGUAGES' data). A failed `run` also goes to the console: `run` has no place in the element.

**S12. The tests of 5.x** add `landing/index.html`, the Python template with its default, and the command line's three templates. `lib/`'s row in the break table gets npm's number and names `mol-view-stories` itself.

**S13. Both guides on `@latest`.** Ask both repositories now to write `@5` in their pages and in the Python default. It costs a line, and takes them off the release day altogether.

### Notes

- N1. "as 5.14.0; read" in Decision 1: move `dependencies` out of it.
- N2. The transformer sentence in Decision 4 and the "broken" row of the table: take out.
- N3. `useRef<View>(null)` assigned to is a type error with React 18's types: `useRef<View | undefined>(undefined)`.
- N4. Browsers keep about sixteen graphics contexts: a list of twenty views loses the first ones. The canvas's error should say it; the guide points to `image()`.
- N5. `throws at once` in `update`, inside an effect, takes React's tree down. Right for an unknown field, wrong for what a visitor typed: keep the list to shapes, never values.
- N6. `sequence: 'protein'`, or a word of three letters, is a valid sequence: warn under five letters.
- N7. `build/esm` serves plugin authors; agents would confuse it with `build/view`. One line in the README, none in the guides.
- N8. The cost to keep: about sixty public names for all of 6.x, two builds, one more package. M1, M10 and S4 take away more than they add.

## 5. Contradictions with the siblings, ruled

| # | This draft | The sibling | Ruling |
|---|---|---|---|
| 1 | languages inside the script | LANGUAGES: a lazy chunk beside the script, found by its address | **Inside.** A plain script cannot share its modules with a second one, so a chunk would bring a second copy of the plugin and its symbol table; and a chunk breaks a page from disk. In the module: a chunk. LANGUAGES' item 4 changes. |
| 2 | `run(text, { language })` reports | LANGUAGES: `run('chimerax', text)`, returns the transcript, throws with `diagnostics` | **`run(text, { language })`, never rejects**, as every call here; the result carries `output` and the diagnostics (S11). Not a silent failure: console and `onError`. |
| 3 | `language` is for commands only | LANGUAGES: `config.targets.defaultLanguage` for text | **`language` sets both.** Who writes `language: 'chimerax'` writes `focus: '/A:45'`. Keywords read the same first, and the prefix `pymol: …` still names another. |
| 4 | selections: PyMOL's in the plain view | LANGUAGES, question 2: ChimeraX's "in the simple build of the CDN too" | **Both**, if together they stay under the start's bound; VMD's with `language`. Measured, not assumed. |
| 5 | `select(selector)` | LANGUAGES: `select(text, { language })` | **No option**: the prefix does it. |
| 6 | `chain`, `resi` refused | LANGUAGES: `at.chain`, `at.resi` | M15. |
| 7 | exports "nothing else" | ASK-TASKS: the call answers `whatIsOn`, `whatThereIs` | M13. The element's symbol gives the `View`, the one object with both; not the plugin. |
| 8 | the simple call first | ASK-TASKS' map: "a structure in a page: `createStructCanvas`"; own values by MolViewSpec's `colorFromUri` | The map's first lines are `createView` and its `colors`. `createStructCanvas` moves to "compose your own". |
| 9 | a legend left out | ASK-TASKS' task 7 asks for one and is judged on its ends | Not in the call. `ViewResult` gives the palette's resolved domain and stops, so a page draws its legend from the truth, not from a guess. |
| 10 | no page for sequences of its own | ASK-TASKS: `molstar-sequence` teaches `createSeqViewer` | The page starts with `createView('app', { sequence })` and goes on from there. |

## 6. What to cut

**The smallest version that would be chosen**: the plain script, global `molstar`, `import … from 'molstar'`, and

```ts
createView(element, { structure, sequence, background_color, focus, onClick, onError })
// structure: entry | url | data + format; representations; colors (one color, theme, rows); labels
// sequence: true | letters
// returns { ready, update, dispose, spec, plugin }
```

It answers nine of the ten; superposition by one field more. It is the first release of the call; the rest comes as it is asked for, since fields are only added.

Cut, or put off to the lane named:

- `highlight`, `select` on the view, `onHover`: put off. The band already links hover.
- `SequenceSpec.spec` and `view.sequence`: cut. Who has a SeqViewSpec uses `createSeqViewer`; two ways in is one too many. `features` and `colors` stay.
- `superseded`: cut. `ok: false` with one issue `view.superseded` says the same.
- `source`'s list: `pdb` and `afdb` in the docs, the rest read without being taught.
- `run`, `script`, `language`, `extensions`: CALL-3, as planned. The author asked for them, so 6.0 has them; but CALL-2 is released to TASKS without them.
- Hashes in the release notes: jsDelivr's own page gives them.
- `language: 'vmd'` in the examples: it stays readable; the docs show PyMOL and ChimeraX.

**Order**: CDN-1 and the copies of `examples/mvs` now (they need no gate on the call). S13 now. The two measurements (M4, contradiction 4) before Gate 1, since four decisions rest on them. Then CALL-1.

**The author's four questions**: 1, yes, with M8. 2, yes, but the global is `molstar` (S1). 3, yes, today. 4, no: read PyMOL's words as an object (M15). **A fifth**: may the plain view have every feature, if its start stays under a bound the author sets (M4)?
