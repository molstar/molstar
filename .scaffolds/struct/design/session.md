# Session: one `repr` tree, snapshots as steps over it, v5 files translated on open

The direction is the author's (2026-11-24: "new session format based
on core/src/repr? and maybe at least partially compatible with the v5 version (translate on open)"); review 1's A1 (the
author, 2026-11-24, "Yes, as recommended"): the engine's state tree is the truth for the `data` level in v6, and the
session tree is its serialized form.

## Intent

A person saves what they built and opens it again, here or on another machine, as one file: the scene's data and how
it is drawn, the settings, the camera, the snapshots of a story, and, in the archive form, the data files themselves.
A host stores the same thing in a state server, in browser storage or in its own database. A file saved by Mol\* 5
(`.molj`, `.molx`) opens too, translated on open, with what could not be translated said; the viewer never writes v5.

The session is the plugin's (`@molstar/struct-plugin`), headless: saving, opening, translating and applying snapshots
are commands that run in Node. The default UI only offers them: Save and Save as are file actions (mod+S,
mod+shift+S, the command menu), never in the export card or on Home; a session file opens through Home's Open files, a
drop or mod+O, as a format like any other (formats.md); the Snapshots panel edits the story. Undo, the light restore on
reload and remote states use the same tree.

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
├── data                    the scene: the engine state tree's cells, serialized at save     committed
├── scene                   canvas look by view id (background, lighting, effects, fog, clipping),
│                           the data palette, look defaults, component options, interactivity committed
├── behaviors               settings of the engine's behaviors that differ from defaults    committed
├── sequences               the sequence view: a SeqViewSpec subtree in its own language     committed
├── sequence-bands          per structure: the band's chains, tracks, letters' colors         committed
├── selections              named selections, as queries                                     committed
├── camera-views            named views: a camera kept under a name                          committed
├── view                    cameras by view id ('main'), the current snapshot                saved, not undone
├── snapshots               the story: steps over the levels above                           saved, not undone
└── assets                  the asset index: id, kind (url | file), name, size, hash         saved
```

**Three places for state** (§committed-vs-transient, §three-state-places):

| Place | What | Saved | Undone |
|---|---|---|---|
| committed | `data`, `scene`, `behaviors`, `sequences`, `sequence-bands`, `selections`, `camera-views` | yes | yes: a checkpoint is the engine's state-tree snapshot for `data` plus a revision of the plugin's levels ([plugin-context.md](plugin-context.md), Undo) |
| saved view | `view` (camera, current snapshot), `snapshots`, `assets` | yes | no: viewing is not editing; the snapshot list's edits are not undone either (plugin-context.md, Undo) |
| transient | hover, highlight, the live selection, focus, a preview, a drag, open panels, a running animation's frame | no | no |

A saved view is a commit (`camera.save-view`: authored, undone, saved with `camera`), unlike the camera's position,
which is the view's (`view`: saved, never undone); the bands are saved with `sequences`. A level whose feature the opening composition lacks is kept as it was and saved back unchanged; a session without a level leaves that level as it is (amendment, CMDS, 2026-11-26).

Layout and preferences are neither: they are the viewer's, kept in the preferences store, never in a session. The canvas's device settings (pixel scale, backend, antialiasing, frame-rate cap, XR) are preferences (canvas.md, The look and the device).
Selection and focus are transient while a person works; a selection they name ("Save as selection") becomes a
`selections` node, a query, and so survives a reload and a change of the structure (Rejected alternatives: bundles).

### The data level: cells as nodes, written at save

When a session is saved, each cell of the engine's state tree is written as one node; when it is opened, each node is
built back as a cell. Between the two the engine's tree is the truth (below). A structure's style layers are
`struct:layer` nodes under its `looks` node ([themes.md](themes.md)): plugin-owned nodes, not transformers, compiled
into the engine's layer cells (themes.md) and serialized from the plugin's own `looks` model.

A cell of the state tree is one node:

```
(structure-from-model :id model-1-asm :type (assembly :id "1") :cell:collapsed true
  (structure-component :id polymer :type (static :id polymer) :label "Polymer"
    (structure-representation-3d :id cartoon :type (cartoon) :color-theme (chain-id) :cell:hidden true)))
```

- **Kind = the transformer**, its namespace the owner's: `molstar:` names are written bare (the language's own), an
  extension's carry its namespace (`anvil:membrane-orientation`). The language's kinds are generated from the
  transformers **the composition lists** (each feature and extension declares the transformers it brings; the engine's
  transformer registry is process-wide, so it is not read for this): each transformer's parameter definition becomes its
  kind's params, so a session validates against exactly what the composition can build.
- **Params = the transformer's params**, in the parameter definitions' JSON spelling (a mapped choice is
  `{ name, params }`, a color an integer, a vector a list). **Bulk data is never in the tree** (§bulk-data-not-nodes):
  raw data (a file's or a pasted string's bytes), per-atom columns and element bundles past
  `config.session.inlineMaxBytes` are written as assets (hashed, in the archive, referenced by id); small typed columns
  (a transfer function's points) stay inline.
- **Params that are not JSON** (slice 0's spike listed them; GATE 1, the author, 2026-11-25, "as recommended"):
  - **Raw data** (`raw-data`'s bytes) is always an asset in the archive, whatever its size, as a string past
    `config.session.inlineMaxBytes` is. Why: bytes in the tree are neither readable nor diffable, and a dcd written
    inline reopened as an error.
  - **A value reference** (`PD.ValueRef`: an external structure's or volume's theme reads it through a function) is
    written as `{ ref }` through the ref ↔ id map below; on open the engine re-binds it to the cell of that ref. Why: the
    function is the engine's way to reach a cell; the cell is what the session names.
  - **Inputs that are not serializable** (`read-file`, `import-json`, `import-string`: a `File` or user data the engine
    marks `isSerializable: false`) follow `config.session.unsavedInputs`: `'asset'` (default) saves the bytes as an
    asset when they are at hand; `'placeholder'`, or no bytes at hand, saves the cell as "not saved", opened as a
    placeholder the person can re-supply (Defaults). Why asset by default: a session that reopens is what Save
    promises; `'placeholder'` is for a host that must not copy a person's files into a session.
  - A param whose default is not a value (a function left uncalled) is an engine bug, fixed in the engine, never
    serialized around.
- **A session round-trips by value, not bytes.** Opening completes params the file left out (`trajectory-from-mmcif`'s
  `undefined` becomes its default), so a session opened and saved again holds equal params, not equal bytes. Tests
  compare the trees by value (params equal, as the spike compared them), never the files. Why: matching bytes would
  mean keeping each param's absence through the engine, which normalizes on build.
- **The cell's own state** is in the `cell:` namespace: `cell:hidden`, `cell:collapsed`, `cell:locked`, `cell:ghost`,
  `cell:tags` (the engine's `isHidden`, `isCollapsed`, `isLocked`, `isGhost`, `tags`). The namespace is **declared in the
  session language** (a typed record on every data kind), so it is validated; repr would otherwise keep a foreign
  namespace unchecked. Why: no transformer param can collide with it.
- **Ids are mapped from refs at the edge.** The engine's refs are its own (generated refs may start with `-`, which
  repr's ids reject; MolViewSpec refs are any string). At save, each ref is written as an id: the ref itself when it is
  a valid id not starting with `r_`, else `r_` plus the ref with `_` and every character an id rejects escaped as
  `_<hex>_`. The map is a bijection with no table: decoding strips `r_` and the escapes, so distinct refs never meet
  in one id and the ids are unique across the `data` level as the refs are (a plugin check stricter than repr's
  sibling rule); slice 0's spike mapped every engine ref of a whole tree back (114). At open, each id is mapped back
  to the ref it came from; an `r_` id that does not decode (a node written by another tool) gets a new ref. References
  between cells (a dependency, an external theme's structure, a
  measurement's atoms) are `ref` params rewritten through the same map. Addresses (`/data/model-1-asm/polymer/cartoon`)
  name nodes in the file; the plugin's own types name cells by ref.
- **The order of children is the cells' order** at save. Identity is repr's Merkle hash (§identity-and-hashing),
  computed, never stored.

### The engine's tree is the truth for `data`; the session is its serialized form

Review 1, A1 (the author, 2026-11-24): for v6, the engine's state tree owns the `data` level. The engine writes that
tree by itself (the focus representation, volume streaming, computed interactions, the structure managers), its builder
has no positional insert, reorder or rename, and its refs are not repr ids; a session tree kept as the truth beside it
would be a second truth read back on every change. So:

- **`data` is serialized at save and built at open.** Commands that commit change the engine's tree through its builder
  inside one engine transaction with a checkpoint ([plugin-context.md](plugin-context.md), Commands and undo); nothing
  is mirrored into a session tree between saves.
- **The plugin's own levels are `repr`-native from the start**: `selections`, `view`, `snapshots`, `sequences` (Seq\*'s
  spec), the plugin-owned parts of `scene` (the look by view, the data palette) and the `looks` nodes live as `repr`
  trees in the plugin's models; a commit on them is a repr patch, and their checkpoint is a revision (cheap, shared
  structure).
- **Undo** holds, per checkpoint, the engine's state-tree snapshot for `data` and the revisions of the plugin's levels
  (plugin-context.md, Undo). A checkpoint's cost grows with the scene; `config.history.limit` (10 steps) and
  `config.history.maxCheckpointBytes` (200 MB, counted as retained heap) bound it, the step limit first: a
  10,000-cell checkpoint retains 0.86 MB (slice 0's measurement, confirmed at GATE 1).
- **Later**: the session tree as the truth (commits as patches, the engine as its runtime) is a row of the replacement
  list, with its trigger (plugin-context.md, Guardrail 5).

### Snapshots: steps over the levels

`snapshots` holds the story's steps in order. A step has a `key` (`#key` links between steps; `snapshot.apply { key }`), a title, a
Markdown description (with command links), a duration, an optional image (an asset), what it includes (data, scene,
behaviors, sequences, selections, camera: the save options), and its content in one of two forms, the writer's choice
per step, as in Seq\*:

- **a patch** over the levels it includes (no base): small when a step changes little;
- **a full state** of those levels: for a step that must not move when the base changes.

A step that includes the camera also keeps the frame each trajectory and particle list is on, so applying it shows the
moment it was taken (the author, 2026-11-25, particles "as recommended"); the frame is viewing, never undone and never in
the session's own `view` (F-TRAJ-2, F-PART-4).

A **transition** is a list of frames, each a patch over the step and a camera, with durations; frames played by
interpolation apply their patch as a preview (transient), never a commit. Applying a step is viewing: the current step
is `view`'s, never an undo step (the saved-view row above). Retake replaces a step's content (and its picture, when it
has one) with the current levels.

- **Add** takes its include set from `config.snapshot.include` (data, scene, camera by default), a standing choice
  beside Add (a setting, `settings.set`), not asked per step; a step's own include set is kept with it.
- **The picture is optional**: a step without one is complete; the list shows pictures only where they exist (its
  compact and expanded views, views.md).
- **A key is renamed with its links**: renaming a step's key rewrites every `#old-key` link in the story's
  descriptions in the same edit of the list; a `#key` naming no step is inert and muted (markdown.md).
- **The list's edits** (add, retake, rename, reorder, remove) are saved, not undone; the last removal has Restore for
  `config.snapshot.restoreMs`, which the viewer sets from `viewerSpec.restoreMs` (plugin-context.md, Undo).

### Assets and the archive

- **Files are assets, never nodes** (§bulk-data-not-nodes): a cell that reads a file names an asset id; the `assets`
  level indexes them (id, kind `url` or `file`, name, size, hash). A URL asset is fetched again on open; a file asset is
  held.
- **Two forms**: the tree alone (JSON, or MessagePack when its columns are large), which reloads URL data and cannot
  reload held files (said on save and on open), and the **archive** (zip): `session.json` (or `.msgpack`), the asset
  index, `assets/<id>` with each held file's bytes, compressed formats stored, not deflated. Opened over the assets
  port, so a host can read an archive from anywhere it can read bytes.
- **Bounds**: a byte limit on held files (the save fails naming the largest files and offers the tree form); a reader's bounds on entries, sizes and depth, configured in [security.md](security.md) (Bounds); opening reads as origin `file`, through the policy, with the unknown-hosts prompt before anything changes (security.md, What an opened file may cause).
- **File names**: `.molsj` (the tree) and `.molsx` (the archive), so a v5 build never misreads a new file; never
  `.molj`/`.molx`, which only the v5 translator reads.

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
4. **Register assets**, then **apply**: replace the committed and saved levels in one engine transaction with a
   checkpoint (one undo step: undoing an open restores the scene before it), in the fixed order (scene
   and component options first, since their effect is baked into the cells; behaviors; data; sequences; selections;
   view; the current snapshot).
5. **Report**: one message with counts ("opened; 3 parts could not be made: <first issue>"), the rest in the log. A
   cell that fails to build leaves its subtree as placeholders; the session still opens. Nothing could be made: it fails
   with the hint that held files live only in the archive form.

### The v5 translator

`translateV5(file) → { session, issues }`, pure, headless, in the plugin; extensions add translators for their own
transformer ids as they get their Struct\* entry. It never writes v5.

**Coverage**: the data tree, assets, the camera, the scene (the look by canvas.md's table), snapshots with their
transitions, and selections (late, as queries). **Dropped**, each with an issue: focus, the behavior tree beyond the
settings of known behaviors, and extension transformer ids no translator claims.

| v5 | Session | Notes |
|---|---|---|
| `StateSnapshot` (any of its three shapes) | root; `entries` → `snapshots` steps | `current` → `view`'s current step; `playback` delay → the story's default duration |
| the first (or current) entry's data tree | `data` | each later entry → a step whose content is the `diff` from the base (a patch), or a full state past a size ratio |
| `build-in.root`, ref `-=root=-` | the `data` level itself | dropped as a node |
| a cell: `transformer`, `params`, `ref`, `parent`, `state`, `tags`, `dependsOn` | node: kind, params, `id`, position, `cell:*`, `cell:tags`, `ref` params | `version` ignored; a ref outside the id pattern (a leading `-`, `=`) gets a new id, remapped everywhere |
| `ms-plugin.download` with a string `url` | its params with a URL asset | v5's `isBinary` kept, `asResponse` written explicitly so the cell reads as it did |
| `ms-plugin.read-file` + `.molx` assets | a file asset, bytes into the archive | in a `.molj`: the asset is missing, said once; the cell is a placeholder |
| `behaviour` tree | `behaviors`: settings of known engine behaviors that differ from defaults | unknown behaviors dropped with an issue; bindings dropped with one issue (the pointer bindings are a plugin behavior, a preference, never set by a session) |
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

**The snapshots path, first version.** The plugin wraps the Mol\* state engine whole for now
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
- **Exporting as MVS comes later** (after the first slices; loading first, F-SESS-11 deferred). When it comes it is a
  subset, lossy by design: what MVS can say (structures, components by selector, representations, colors, labels,
  camera, snapshots, data in an archive). What it cannot (extension cells, component options, behaviors, custom
  per-cell state) is listed in the export's report; an export never fails for it.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import { type SessionKind, type StructExtension, type StructPlugin, type V5Translator } from '@molstar/struct-plugin';
// the codecs and the v5 translation: an entry of their own, the plugin loads them with the first save or open
import { sessionCodecs, translateV5 } from '@molstar/struct-plugin/session-io';

declare const text: string;
declare const composition: { v5Translators: readonly V5Translator[] };
declare const MembraneOrientationKind: SessionKind;

export async function exampleSession(plugin: StructPlugin) {
  // Save: a command; the archive is the default when anything is held.
  const saved = await plugin.commands.run('session.save', {
    form: 'archive',
    include: ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
  });
  // → { ok: true, value: { name: '1cbs.molsx', bytes: Uint8Array, issues: [] } }

  // Open: any source; the report says what could not be made.
  if (!saved.ok || !saved.value) return;
  const report = await plugin.commands.run('session.open', { file: saved.value });
  // → { ok: true, value: { opened: true, cells: 42, placeholders: 0, issues: [...] } }

  // Headless translation, e.g. in a converter script.
  const { session, issues } = translateV5(JSON.parse(text), { translators: composition.v5Translators });
  const json = sessionCodecs.json.encode(session);

  // Snapshots: a step is a patch over the levels it includes.
  await plugin.commands.run('snapshot.add', { title: 'Binding site', include: ['data', 'camera'] });
  await plugin.commands.run('snapshot.apply', { key: 'binding-site' }); // viewing: no undo step
  const steps = plugin.models.snapshots.steps.value; // read-only, reactive
  return { report, issues, json, steps };
}

// An extension registers its translator with its kinds.
export const AnvilExtension: StructExtension = {
  id: 'anvil',
  title: 'Membrane orientation',
  session: {
    kinds: [MembraneOrientationKind],
    translate: [
      {
        v5: 'ms-plugin.membrane-orientation-3d',
        to: (cell, ctx) => ctx.node('anvil:membrane-orientation', cell.params),
      },
    ],
  },
};
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/session.ts`.

**Views**: `view` keeps a camera per view id (plugin-context.md, Views); a session saved with one view opens in a
  plugin with one, a camera for a view that is not attached is kept and applied when a view of that id attaches, and a
  step's camera names its view (default `'main'`).

## Defaults

- **An input saved as an asset** reopens as it was: nothing is drawn for it beyond the cell's own row.
- **A placeholder** (an input saved "not saved", `'placeholder'` or no bytes at hand) is the cell's row in Scene and
  in the state tree with a muted "Not saved" line and a **Re-supply** action that opens the file picker (or the paste
  form for `import-string`) and rebuilds the cell and its subtree in place, one undo step; its subtree waits as
  placeholders until then. The open's one message counts them ("opened; 2 inputs to re-supply"); the save that wrote
  them said so once ("2 inputs not saved").

**Mock**: not drawn yet; the row is the scene's failed-cell row with a different line and action (views.md), played
when slice 1 builds session open. **Precedent**: a document editor's missing linked image (a box naming the file,
Relink).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.session.form` | `archive` when a held file exists, else `tree` | a session that reopens | always ask |
| `config.session.maxHeldBytes` | 1 GiB | a browser holds the zip in memory | host's |
| `config.session.include` | data, scene, behaviors, sequences, selections (the named ones), camera | what a person expects back; a named selection is what they chose to keep | per save |
| `config.snapshot.include` | data, scene, camera | a step shows a scene from a view; behaviors and sequences rarely differ per step | any set of the levels; changed beside Add |
| `config.session.stepForm` | patch, full state past half the base's size | small files, stable steps | always full |
| `config.history.applyBudgetMs` | 500 | a step that takes longer is said, undo stays on | off |
| `config.session.encoding` | `auto`: JSON; MessagePack when a column exceeds 64 kB | readable by default | `json` always; `msgpack` always |
| `config.session.inlineMaxBytes` | 64 kB | past it, columns and bundles are assets (raw data always is) | a host's |
| `config.session.keepRequestHeaders` | off | a URL asset's headers and body (a token) never travel in a shared file | on, for a host's private archive |
| `config.session.fullRatio` | 0.5 | `stepForm`'s "half the base's size", one number a host tunes beside it | any share |
| `config.snapshot.restoreMs` | 8,000 ms | the last removal's Restore; the viewer sets it from `viewerSpec.restoreMs` (one restore time) | any |
| `config.session.unsavedInputs` | `'asset'`: a non-serializable input's bytes saved as an asset when at hand | a session that reopens is what Save promises | `'placeholder'`: saved as "not saved", re-supplied on open (a host that must not copy a person's files) |

- **`form` is `auto`, `archive` or `tree`**, never `ask`: the headless plugin asks nothing; a host that asks shows its
  own dialog and passes the answer to `session.save`.
- **The restore time is the plugin's** (`config.snapshot.restoreMs`): `snapshot.restore-removed` decides "too late"
  in a headless plugin, which has no viewer spec; the viewer writes `viewerSpec.restoreMs` into it, so one restore time
  holds.
- **`plugin.models.session`**: `placeholders` (what the last open could not make, saved back unchanged), `lastOpen`
  (its report) and `summary` (what is loaded, formats.md: Home's line reads it). Why one model: a host's panel reads
  the session's state where Home does.

## Rejected alternatives

- **The v5 format, extended.** Every entry repeats the whole state; bundles break when a structure is rebuilt
  differently; refs are global UUIDs no person reads; nothing validates it as a language. Translating once is cheaper
  than carrying it.
- **MolViewSpec as the session.** It cannot hold what the plugin built that MVS does not describe (extension cells,
  cell state, component options, behaviors, undo revisions); extending it would fork MVS.
- **The session tree as the truth for `data`, commits bridged into the engine as patches** (the first draft): the
  engine writes the data tree outside commands, has no positional insert or reorder, and its refs are not repr ids, so
  the tree would be read back on every settle (a second truth and a whole-tree diff). Kept as a replacement-list row.
- **Selections as index bundles.** Tied to one structure's hash and unit layout; a query survives a rebuild.
- **The behavior tree in the file.** The composition decides which behaviors exist; a session sets only the engine
  behaviors' settings. The plugin's behaviors ([composition.md](composition.md), Behaviors) are not in a session at all:
  their on/off and params are the person's preferences, and a file never changes what the plugin does on its own.

## Consequences

- `@molstar/struct-plugin` gains a session module: the language (generated from the composition's listed
  transformers), codecs, the archive, the ref ↔ id map, `session.save`, `session.open`, `session.clear`, the v5
  translator and the MVS bridge. `plugin-context.md` and `commands.md` take its commands; `composition.md` its registry of
  translators; `formats.md` the sniffing on open; `extensions.md` how an extension adds kinds and translators.
- `@molstar/core/repr` may need: a language generated at run time from a registry (its kinds not known at build time),
  and a check for ids unique across a level (or the plugin's own check). Each is the author's call (packages draft).
- The MVS runtime builds cells through the new context's builder (its port is `plugin-context.md`'s).
- Performance representatives (budgets and their fallback triggers in plugin-context.md, Performance): open, save and
  translate a session of 2,000 cells and 20 steps (≤ 2 s, Node); a checkpoint at 10,000 cells (≤ 50 ms, ≤ 20 MB
  retained; 3.1–3.2 ms and 0.86 MB at GATE 1); undo of a one-cell change.
- Slice 0's spike: save then open round-trips every built-in transformer's params by value; the non-JSON ones decided
  at GATE 1 (Data: raw data as assets, value references as `{ ref }`, unsaved inputs by `config.session.unsavedInputs`).
- Edge cases: a session needing a missing extension; a held file missing in the tree form; a v5 file with unknown
  transformer ids; a bundle whose structure differs; a step whose patch no longer applies to its base (the step is said
  stale and offered as Retake); a partial camera; two refs that remap to the same id (none can, by the bijection: a
  test of it); a cell failing to build on open.

## Tensions

- **Checkpoints of the engine's tree** cost with the scene (not shared structure); bounded by count and bytes, and
  the reason the session tree as the truth stays on the replacement list.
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
| one language, its levels and their places | plugin/session › Session |
| cells as nodes, `cell:` namespace, ids as refs; params that are not JSON; a round trip by value | plugin/session › Session › Data |
| the engine's tree as the truth for `data`, serialized at save; the plugin's levels repr-native | plugin/session › Session › Runtime |
| snapshots as steps | plugin/session › Session › Snapshots |
| assets and the archive | plugin/session › Session › Archive |
| opening, its order and report | plugin/session › Session › Opening |
| the v5 translator | plugin/session › Session › v5 |
| MolViewSpec in and out | plugin/session › Session › MolViewSpec |

