# Session: one `repr` tree, snapshots as steps over it, v5 files translated on open

**Provisional.** The direction is the author's (2026-11-24: "new session format based on core/src/repr? and maybe at
least partially compatible with the v5 version (translate on open)"); the details below are a proposal. Gate 0 settles
them (Gate questions, at the end).

## Intent

A person saves what they built and opens it again, here or on another machine, as one file: the scene's data and how
it is drawn, the settings, the camera, the snapshots of a story, and, in the archive form, the data files themselves.
A host stores the same thing in a state server, in browser storage or in its own database. A file saved by Mol\* 5
(`.molj`, `.molx`) opens too, translated on open, with what could not be translated said; the viewer never writes v5.

The session is the plugin's (`@molstar/struct-plugin`), headless: saving, opening, translating and applying snapshots
are commands that run in Node. The default UI only offers them (the Export card's Session section, Open on Home, the
Snapshots panel). Undo, the light restore on reload and remote states use the same tree.

## Precedents

- **The v5 session format** (`.molj`, `.molx`): a list of snapshot entries, each a whole serialized plugin state (the
  data tree in pre-order with global refs and transformer ids, the behavior tree, camera, canvas props, component
  options, focus and selection as index bundles, animation, transitions as full trees per frame), and in `.molx` a zip
  of `state.json`, `assets.json` and the held files. Taken: the parts a session holds, the archive's layout (an index
  and the bytes by asset id, compressed formats stored), the fixed apply order, "validate every id before anything
  changes", "an unregistered theme or representation name falls back to the default with one warning per name". Not
  taken: the whole state per entry (every snapshot repeats every cell), index bundles (tied to one structure's hash and
  unit layout), the behavior tree in the file (the composition owns which behaviors exist), the version hash per
  transform, the three tolerated top-level shapes.
- **MolViewSpec** (`.mvsj`, `.mvsx`): a declarative tree of what to show (`{ kind, params, children }`), snapshots with
  descriptions and animations, an archive with the data. Taken: snapshots as named, described steps with timing, the
  archive form, a tree a person can read. Not taken as the session itself: it says what to show, not how the plugin
  built it (no cell state, no component options, no extension nodes, no undo), so it is a source the session loads and
  an export the session offers (Decision, MolViewSpec).
- **SeqViewSpec** (Seq\*): one language on `@molstar/core/repr`, JSON by default with MessagePack for large data and
  S-expression printing for inspection; revisions as the truth and patches derived (`repr/patch`); story steps stored
  as a full state or as a patch, the writer's choice per step; archives as zip over the assets port. Taken whole: the
  session is a language of the same kind, and a Seq\* spec is a subtree inside it.

## Decision

### One language, one tree

The session is one tree in one language, `molstar-session`, described as data (`defineLanguage`) and validated with
every issue (§one-recursive-form, §versioned-representations). Its root holds levels, each a container kind:

```
session                     version, title, description, requires (extensions and their versions)
├── data                    the scene: the state tree's cells as nodes                       committed
├── scene                   canvas look by view id (background, lighting, effects, fog, clipping),
│                           the data palette, look defaults, component options, interactivity committed
├── behaviors               settings of the composition's behaviors that differ from defaults committed
├── sequences               the sequence view: a SeqViewSpec subtree in its own language     committed
├── selections              named selections, as queries                                     committed
├── view                    cameras by view id ('main'), the current snapshot                saved, not undone
├── snapshots               the story: steps over the levels above                           saved, not undone
└── assets                  the asset index: id, kind (url | file), name, size, hash         saved
```

**Three places for state** (§committed-vs-transient, §three-state-places):

| Place | What | Saved | Undone |
|---|---|---|---|
| committed | `data`, `scene`, `behaviors`, `sequences`, `selections` | yes | yes: a checkpoint is a revision of these levels |
| saved view | `view` (camera, current snapshot), `snapshots`, `assets` | yes | no: viewing is not editing; the snapshot list is its own edits |
| transient | hover, highlight, the live selection, focus, a preview, a drag, open panels, a running animation's frame | no | no |

Layout and preferences are neither: they are the viewer's, kept in the preferences store, never in a session. The canvas's device settings (pixel scale, backend, antialiasing, frame-rate cap, XR) are preferences (canvas.md, The look and the device).
Selection and focus are transient while a person works; a selection they name ("Save as selection") becomes a
`selections` node, a query, and so survives a reload and a change of the structure (Rejected alternatives: bundles).

### The data level: cells as nodes
A structure's style layers are `struct:layer` nodes under its `looks` node ([themes.md](themes.md), Style layers are
nodes over targets).


A cell of the state tree is one node:

```
(structure-from-model :id model-1-asm :type (assembly :id "1") :cell:collapsed true
  (structure-component :id polymer :type (static :id polymer) :label "Polymer"
    (structure-representation-3d :id cartoon :type (cartoon) :color-theme (chain-id) :cell:hidden true)))
```

- **Kind = the transformer**, its namespace the owner's: `molstar:` names are written bare (the language's own), an
  extension's carry its namespace (`anvil:membrane-orientation`). The language's kinds are generated from the transformer
  registry of the composition: each transformer's parameter definition becomes its kind's params, so a session
  validates against exactly what the composition can build.
- **Params = the transformer's params**, in the parameter definitions' JSON spelling (a mapped choice is
  `{ name, params }`, a color an integer, a vector a list); declared columns for large arrays (raw data, per-atom
  values, a transfer function's points) are typed columns (§bulk-data-not-nodes holds for files: those are assets).
- **The cell's own state** is in the `cell:` namespace (repr's extension params): `cell:hidden`, `cell:collapsed`,
  `cell:locked`, `cell:ghost`, `cell:tags`. Why: no transformer param can collide with it, and a transformer's params are
  validated with nothing else mixed in.
- **Ids are the cells' refs.** A node's `id` is its cell's ref, unique across the whole `data` level (a plugin check
  stricter than repr's sibling rule), so the runtime's ref and the session's id are one word and an address
  (`/data/model-1-asm/polymer/cartoon`) and a bare id (`cartoon in /data`) name the same cell. A cell that refers to
  another (a dependency, an external theme's structure, a measurement's selection) holds a `ref` param.
- **The order of children is the cells' order.** The tree is the data; no version hash per node: identity is repr's
  Merkle hash (§identity-and-hashing), computed, never stored.

### The session tree is the truth; the state tree is its runtime

Committed state lives in the session tree (§declarative-representations, §executors-not-truth). The plugin keeps the
state tree (`@molstar/core/state`) as the runtime that builds objects from it: a commit is a repr patch over the
`data` level, applied to the session tree, then given to the state tree as the matching builder operations (set →
update params, insert → apply, remove → delete, move → reorder). A command never edits the state tree directly.

- **Checkpoints are revisions.** The undo history (`@molstar/ui`'s `HistoryModel`) holds revisions of the committed
  levels: immutable roots sharing structure, so a checkpoint is a pointer, cheap at any size. Undo applies the diff
  from the current revision to the checkpoint. A Seq\* edit is one participant of the same history: its spec is the
  `sequences` subtree, one revision with the rest.
- **Changes outside the commands** (a host reaching into the state tree) are read back into the session tree as a
  patch on the next settle, and the history marks earlier checkpoints unsafe, said in History.
- **A large scene** keeps undo: a revision costs no copy. The size bound that turns undo off is not needed; a time bound
  on applying a step stays (Configuration).

### Snapshots: steps over the levels

`snapshots` holds the story's steps in order. A step has an `id` (its key: `#id` links between steps), a title, a
Markdown description (with command links), a duration, an optional image (an asset), what it includes (data, scene,
behaviors, sequences, selections, camera: the save options), and its content in one of two forms, the writer's choice
per step, as in Seq\*:

- **a patch** over the levels it includes (no base): small when a step changes little;
- **a full state** of those levels: for a step that must not move when the base changes.

A **transition** is a list of frames, each a patch over the step and a camera, with durations; frames played by
interpolation apply their patch as a preview (transient), never a commit. Applying a step is viewing: the current step
is `view`'s, never an undo step (the saved-view row above). Retake replaces a step's content with the current levels.

### Assets and the archive

- **Files are assets, never nodes** (§bulk-data-not-nodes): a cell that reads a file names an asset id; the `assets`
  level indexes them (id, kind `url` or `file`, name, size, hash). A URL asset is fetched again on open; a file asset is
  held.
- **Two forms**: the tree alone (JSON, or MessagePack when its columns are large), which reloads URL data and cannot
  reload held files (said on save and on open), and the **archive** (zip): `session.json` (or `.msgpack`), the asset
  index, `assets/<id>` with each held file's bytes, compressed formats stored, not deflated. Opened over the assets
  port, so a host can read an archive from anywhere it can read bytes.
- **Bounds**: a byte limit on held files (the save fails naming the largest files and offers the tree form); a reader's bounds on entries, sizes and depth, configured in [security.md](security.md) (Bounds); opening reads as origin `file`, through the policy, with the unknown-hosts prompt before anything changes (security.md, What an opened file may cause).
- **File names**: new extensions, never `.molj`/`.molx` (Gate question 4).

### Encodings and versions

JSON by default, MessagePack for large typed columns, S-expression printing for inspection and tests, never a file
type (as Seq\*). The language has one semver; a reader migrates older minor and major versions with explicit
tree-to-tree functions and refuses a newer major with an issue. An extension's kinds and params carry its namespace and
the extension's version in `requires`; a session that needs an extension the composition lacks opens with that
subtree kept and inert (a placeholder cell, said once), and saves it back unchanged.

### Opening

One command, `session.open`, for every source (a file, bytes, a URL, a state server id, browser storage):

1. **Read**: sniff the bytes (zip, MessagePack, JSON), then the content: a `molstar-session` root, a v5 snapshot, an
   MVS document. Unreadable content is "not a session", nothing changes.
2. **Translate** (v5 only) and **migrate** (an older session) to the current tree, collecting issues.
3. **Load extensions** the session requires (lazy ones first); validate the whole tree against the composition's
   language: every unknown kind is found **before anything changes**.
4. **Register assets**, then **apply**: replace the committed and saved levels in one commit, in the fixed order (scene
   and component options first, since their effect is baked into the cells; behaviors; data; sequences; selections;
   view; the current snapshot).
5. **Report**: one message with counts ("opened; 3 parts could not be made: <first issue>"), the rest in the log. A
   cell that fails to build leaves its subtree as placeholders; the session still opens. Nothing could be made: it fails
   with the hint that held files live only in the archive form.

### The v5 translator

`translateV5(file) → { session, issues }`, pure, headless, in the plugin; extensions add translators for their own
transformer ids. It never writes v5.

| v5 | Session | Notes |
|---|---|---|
| `StateSnapshot` (any of its three shapes) | root; `entries` → `snapshots` steps | `current` → `view`'s current step; `playback` delay → the story's default duration |
| the first (or current) entry's data tree | `data` | each later entry → a step whose content is the `diff` from the base (a patch), or a full state past a size ratio |
| `build-in.root`, ref `-=root=-` | the `data` level itself | dropped as a node |
| a cell: `transformer`, `params`, `ref`, `parent`, `state`, `tags`, `dependsOn` | node: kind, params, `id`, position, `cell:*`, `cell:tags`, `ref` params | `version` ignored; a ref outside the id pattern (a leading `-`, `=`) gets a new id, remapped everywhere |
| `ms-plugin.download` with a string `url` | its params with a URL asset | v5's `isBinary` kept, `asResponse` written explicitly so the cell reads as it did |
| `ms-plugin.read-file` + `.molx` assets | a file asset, bytes into the archive | in a `.molj`: the asset is missing, said once; the cell is a placeholder |
| `behaviour` tree | `behaviors`: settings of known behaviors that differ from defaults | unknown behaviors dropped with an issue; bindings translated where the command exists |
| `camera.current` (possibly partial) | `view.cameras.main` | missing fields from the defaults; `camera.focus` targets → refs |
| `canvas3d`, `canvas3dContext`, `interactivity`, `structureComponentManager` | `scene` (the look, by canvas.md's table); device props dropped with one info line | unknown props dropped with one issue per name |
| `structureSelection` bundles, `structureFocus` | `selections` (queries); focus dropped | late: a bundle becomes a query against the structure once built; if the structure's hash differs, dropped with an issue |
| `transition.frames` (full trees) | the step's transition frames as patches | `diff` per frame |
| `animation`, `startAnimation` | the step's animation (by name, when registered) | unknown name: dropped with an issue |
| `onLoadMarkdownCommands`, description links | the step's description; command links translated where a command exists | others kept as text, with an issue |
| `custom` (host state) | through registered custom-state translators | unknown keys dropped with an issue |
| an extension transformer id | the extension's translator, if registered | else the cell and its subtree are dropped: one issue listing the ids and counts |
| a theme, representation or bond provider name not registered | kept; the default used when built | one warning per name, as v5 did |

Issues use stable codes (`struct.session.v5.unknown-transformer`, `.missing-asset`, `.bundle-mismatch`,
`.unknown-behavior`, `.partial-camera`, …), severity warning unless nothing could be made.

### MolViewSpec

**Provisional: the snapshots path.** The plugin wraps the Mol\* state engine whole for now
([plugin-context.md](plugin-context.md)), and the MVS runtime writes its snapshots into that engine's snapshot list.
In the first version the session's `snapshots` level is filled by translating that list after a load (one step per
entry, one commit), and applying a step goes through the engine; the steps-as-patches form below holds for the data
levels from the start. Settled when the MVS runtime takes a port of its own (a sink for its cells and steps), which is
also when the wrapped engine's snapshot list stops being used.

- **Loading an MVS** (`.mvsj`, `.mvsx`) builds cells into `data` through the MVS runtime (one commit, one undo step),
  its snapshots into `snapshots` steps (each a full state of the levels it sets, with its description, duration and
  transition), its archive's files into `assets`. A cell built from MVS carries `cell:tags` naming its MVS node, so the
  scene tree can show where it came from.
- **Opening an MVS as a session** (the session's Open given an MVS) is the same with the scene cleared first.
- **Exporting as MVS** is a subset, lossy by design: what MVS can say (structures, components by selector,
  representations, colors, labels, camera, snapshots, data in an archive). What it cannot (extension cells, component
  options, behaviors, custom per-cell state) is listed in the export's report; an export never fails for it.

### Code mocks

```ts
// Save: a command; the archive is the default when anything is held.
const file = await plugin.commands.run('session.save', { form: 'archive', include: { selections: true } });
// → { name: '1cbs.molsx', bytes: Uint8Array, issues: [] }

// Open: any source; the report says what could not be made.
const report = await plugin.commands.run('session.open', { source: { kind: 'file', file } });
// → { opened: true, cells: 42, placeholders: 0, issues: [...] }

// Headless translation, e.g. in a converter script.
import { translateV5 } from '@molstar/struct-plugin/session/v5';
const { session, issues } = translateV5(JSON.parse(text), { translators: composition.v5Translators });
const json = sessionCodecs.json.encode(session);

// An extension registers its translator with its kinds.
export const AnvilExtension = defineStructExtension({
    name: 'anvil',
    kinds: [MembraneOrientationKind],
    v5: { 'ms-plugin.membrane-orientation-3d': (cell, ctx) => ctx.node('anvil:membrane-orientation', cell.params) },
});

// Snapshots: a step is a patch over the levels it includes.
await plugin.commands.run('snapshot.add', { title: 'Binding site', include: ['data', 'camera'] });
await plugin.commands.run('snapshot.apply', { id: 'binding-site' }); // viewing: no undo step
const steps = plugin.session.state.value.snapshots.children;            // read-only, reactive
```

- **Views**: `view` keeps a camera per view id (plugin-context.md, Views); a session saved with one view opens in a
  plugin with one, a camera for a view that is not attached is kept and applied when a view of that id attaches, and a
  step's camera names its view (default `'main'`).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `session.form` | `archive` when a held file exists, else `tree` | a session that reopens | always ask |
| `session.maxHeldBytes` | 1 GiB | a browser holds the zip in memory | host's |
| `session.include` | data, scene, behaviors, sequences, camera; selections off | what a person expects back | per save |
| `session.stepForm` | patch, full state past half the base's size | small files, stable steps | always full |
| `history.applyBudgetMs` | 500 | a step that takes longer is said, undo stays on | off |
| `session.encoding` | JSON; MessagePack when a column exceeds 64 kB | readable by default | always MessagePack |

## Rejected alternatives

- **The v5 format, extended.** Every entry repeats the whole state; bundles break when a structure is rebuilt
  differently; refs are global UUIDs no person reads; nothing validates it as a language. Translating once is cheaper
  than carrying it.
- **MolViewSpec as the session.** It cannot hold what the plugin built that MVS does not describe (extension cells,
  cell state, component options, behaviors, undo revisions); extending it would fork MVS.
- **The state tree as the truth, serialized at save.** Simpler at first, but undo then needs its own snapshots of the
  state tree, a session and a checkpoint drift apart, and every change outside the commands goes unseen. Kept as the
  fallback if the patch bridge proves costly (Tensions).
- **Selections as index bundles.** Tied to one structure's hash and unit layout; a query survives a rebuild.
- **The behavior tree in the file.** The composition decides which behaviors exist; a session sets only their settings.

## Consequences

- `@molstar/struct-plugin` gains a session module: the language (generated from the composition's registry), codecs,
  the archive, `session.save`, `session.open`, `session.clear`, the v5 translator, the MVS bridge, and the patch bridge
  to the state tree. `plugin-context.md` and `commands.md` take its commands; `composition.md` its registry of
  translators; `formats.md` the sniffing on open; `extensions.md` how an extension adds kinds and translators.
- `@molstar/core/repr` may need: a language generated at run time from a registry (its kinds not known at build time),
  and a check for ids unique across a level (or the plugin's own check). Each is the author's call (packages draft).
- The MVS runtime builds cells through the new context's builder (its port is `plugin-context.md`'s).
- Performance representatives: open, save and translate a session of 2,000 cells and 20 steps; a checkpoint at 10,000
  cells (no allocation proportional to the scene); undo of a one-cell change (proportional to the change).
- Edge cases: a session needing a missing extension; a held file missing in the tree form; a v5 file with unknown
  transformer ids; a bundle whose structure differs; a step whose patch no longer applies to its base (the step is said
  stale and offered as Retake); a partial camera; two refs that remap to the same id; a cell failing to build on open.

## Tensions

- **The patch bridge.** Every commit goes session tree → patch → state builder. Its cost and the cases where a
  transformer's params are not plain data (functions, live objects) decide whether the session tree can be the truth;
  measured first in the plugin's first slice, with the fallback above.
- **Generated language vs a fixed one.** A language generated from the registry validates exactly what the composition
  builds, but its version moves with every transformer; the language's own version covers only the levels and the cell
  namespace, the transformers' params are versioned by the extensions that own them.
- **Stricter ids than repr's.** Cells need ids unique across the level; repr needs them unique among siblings. The plugin
  checks the stronger rule.

## Self-check

The claim: one tree holds everything a person expects back, and everything else is derived or transient. Negated:
something a person expects back is not in the tree. That world explains a "lost my selection" or "lost my colors"
report: covered by `selections` and `scene`; it also explains layout loss, which is preferences', on purpose.

## In the specs

| Decision | Where |
|---|---|
| one language, its levels and their places | plugin › Session |
| cells as nodes, `cell:` namespace, ids as refs | plugin › Session › Data |
| the session tree as the truth, checkpoints as revisions | plugin › Session › Runtime |
| snapshots as steps | plugin › Session › Snapshots |
| assets and the archive | plugin › Session › Archive |
| opening, its order and report | plugin › Session › Opening |
| the v5 translator | plugin › Session › v5 |
| MolViewSpec in and out | plugin › Session › MolViewSpec |

## Gate questions

1. **The session tree as the truth** (the state tree its runtime, commits as patches), with "serialize at save" as the
   fallback if the bridge costs? Recommended: yes, measured in the first slice.
2. **Cell state in the `cell:` namespace** (`cell:hidden`, `cell:tags`) rather than a nested params group? Recommended:
   yes.
3. **Snapshots as steps** (patch or full state per step) rather than v5's whole state per entry? Recommended: yes, as
   Seq\* stories.
4. **File extensions**: new ones, so a v5 build never misreads a new file. Recommended: `.molsj` (tree) and `.molsx`
   (archive); alternatives `.mol6j`/`.mol6x`, or keeping `.molj`/`.molx` and telling them apart by content.
5. **v5 coverage**: translate the data tree, assets, camera, scene, snapshots with transitions, and selections (late,
   as queries); drop focus, the behavior tree beyond settings, and unknown extension ids with issues. Recommended: this
   set; extensions add their own translators as they get their Struct\* entry.
6. **Export as MVS** in the first version, or later? Recommended: later (after the first slices), loading MVS first.
