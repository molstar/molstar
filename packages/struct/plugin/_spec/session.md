# Struct\* plugin: session, presets, themes

Part of the specification indexed in [README.md](README.md).

## Session

One tree in one language, `molstar-session` (`src/session/`), on `@molstar/core/repr`: levels `data`, `scene` (component
options, interactivity, the look by view), `behaviors`, `sequences`, `selections`, `view` (cameras by view id, the
current step), `snapshots`, `assets`. Committed: data, scene, behaviors, sequences, selections; saved, not undone: view,
snapshots, assets. `plugin.models.session`: the placeholders, the last open's report, the summary. What saving and
opening run (the language, codecs, patches, the archive) is `session/io.ts` (internal; `/session-io` is the entry),
loaded at the first save or open: a plugin that never saves carries none of it (+13 kB eager, 110 kB lazy, gzipped). An
app that saves where chunks may no longer come asks for it ahead (`@molstar/struct-plugin/session/io`). The `session`
feature brings `session.save` (output), `session.open` and `session.clear` (commit: one undo step; clear asks first,
`struct.session.confirm-required`); `sequences` and `selections` are written by their areas. A save may carry v5's
`image` and `durationInMs`: `thumbnail` (a PNG data URL the caller made, at most 1 MB, checked in the save's chunk:
`struct.session.bad-thumbnail`) and `durationMs`, in the root as `thumbnail` and `duration-ms`. v5's `canvas3d` and
`interactivity` are the `scene` level's; its `canvas3dContext` is not saved (the device is never the session's), nor
`animation` (no animation yet).

- **Levels**: a checkpoint level with a `session` descriptor (`CheckpointSession`: its node kind, its items' kind and
  param, the save's include it goes with, ids as refs or not (any other id is any text, a view's name: written as a ref
  is), its value as items and back) is a level of a saved session; save and open walk the checkpoint levels (one
  registry). A save writes each non-empty one; an open restores each the session has and leaves one it lacks as it is
  (as the core's levels), or restores its `absent` value when it names one and the session holds the level's include
  (its `scene` node: v5's do; the palette's legacy, EC-316; a session saved without the include leaves the level as it
  is); `session.clear` empties them (`value([])`), and a level as cleared counts as empty. The component options a
  session or its step put there go with it, those the person set stay, also where the session had the same
  (`LookLevel`'s `own`: the act, not the difference); an undo has both again, and the level picks are made at. A level
  with an `absent` value whose include writes no node of its own (the bands) is written empty when it has no items: the
  sign that there were none, so an open takes away the plugin's; a session without it leaves them. A root level whose
  feature this composition lacks is kept opaque (`plugin.models.session`'s part, a checkpoint level of its own) and
  saved back unchanged (EC-141), one `struct.session.unknown-kind` issue each on open. The camera kept is the view it
  comes to (a move under way ended), and set on open over any move asked while the tree is made; one nobody placed is
  written with `fits` and is the canvas's own again (as before a reload), so what is loaded next is framed.
  `camera-views` (the camera's named views, with `camera`), `sequence-bands` (the bands of the loaded structures and
  what a person changed in each, with `sequences`, ids the structures'; loading › Tracks, Edits), `selections` (with
  `selections`; Selection › Named), `structure-numbers` (with `scene`, ids the structures'; Scene › Numbers),
  `palette-places` (with `scene`; Themes › Several structures; told before the cells are made, the level's `before`) and
  `palette` (the scene's, with `scene`; Themes › Palette). The looks stay on their own provider (`session/looks.ts`:
  TODO, a level like these); a look's `background.own` says whether a person set its background's color, and one saved
  without it is judged by the color, the defaults' unset (Canvas › The shown background). Why: black picked in a light
  theme is the default color too, and opened again it must stay black.

### Summary

`models.session.summary` (`session/summary.ts`): what is loaded, from the scene's roots and their facts; `undefined`
while nothing is. `title` (the one structure's label, else "N structures"; with none, the one root's label, else "N
items"), `structures`, `atoms` (`undefined` while a structure's count is pending), `volumes`, `others` (roots that are
not structures) and `text`, the line ("1CBS · 1,213 atoms", "2 structures · 4,523 atoms · 1 more"; the atoms left out
while pending). It follows the scene only while something listens (a read with none counts once): the facts are counted
when read (Scene › Facts), never because a plugin was made (the feature depends on `scene`); `subscribe` replays the
current value as a `State`'s does, `listen` tells changes only. Why the plugin's: Home's line (viewer › Home) and a
host's own panel read one value.

### Data

- **The language is built at the first save or open** (`languageOf`), from the transformers the composition lists: the
  built-in features' (`session/transformers.ts`), a feature's `session.transformers` and `session.kinds`, and each
  registered format's own (`DataFormatProvider.transformers`: a format brings the cells its reader makes, no list of
  formats beside), never from the engine's process-wide registry. A test compares the two: a transformer the default
  composition carries and lists nowhere fails it. Why: a cell nobody lists is saved, and opens as a placeholder: a
  person's saved work, empty. Such a cell is said by the save too (`struct.session.unlisted-kind`), while the scene is
  still there; its raw data is in the file, so a composition that lists the kind opens it.
- **Transformers in a chunk** (`FeatureSession.late`: MolViewSpec's runtime, the particles): an open that meets a kind
  nothing here makes loads them, one feature after the other until it is known (the one it looks like first, `likely`:
  only an order); a chunk that fails is `struct.session.late-failed`, its cells placeholders, the rest open, and opening
  again loads it again. No list of their kinds is kept, so none can be forgotten.
- **The language's kinds.** A kind is the transformer's id: `ms-plugin.x` is `x`, `ns.x` is `ns:x`; its params are the
  definition's names (values `any`: the engine checks and completes them on build). A kind whose params are its input's
  (a definition's function that takes it, or `SessionKind.open`) is open (the names a saved cell has are not checked, as
  a kind no transformer makes: a name it cannot know must not refuse a person's file): the engine's shape
  representation, the shape feature's (`shape-representation-3d`), its params its shape's, so a session's shapes (a
  kinemage's, the tunnels') draw again. Checked by repr's `defineLanguage`; no repr change.
- **Each cell is one node**, in the cells' order: kind, `id` the ref through the ref ↔ id map, params in the
  definitions' JSON spelling. The cell's state is the `cell:` namespace (`cell:hidden`, `collapsed`, `locked`, `ghost`,
  `hidden-parts`: the contents an eye hid, by their items, `tags`, `depends-on`). repr declares no param with a `:` and
  carries a foreign key unchecked, so the plugin checks it (`checkSession`), and that ids are unique across the `data`
  level (repr's are among siblings).
- **The ref ↔ id map**: a ref that is an id not starting with `r_` is its own id; any other is `r_` plus the ref with
  `_` and every character an id rejects as `_<hex>_`. A bijection with no table; an `r_` id that does not decode
  (another tool's) gets a new ref. Step keys use it too.
- **What JSON lacks**: an absent value is left out (opening completes it: a session round-trips by value, never bytes);
  a value reference is `{ ref }` (the engine binds `getValue` on build); an asset is `{ _asset: <id> }`; a record key
  `kind`, a reserved one or one starting with `_` gets one more `_`; a function or a bigint is dropped
  (`struct.session.param-dropped`, an engine bug where it is a default). JSON is read by `JSON.parse`, never repr's
  exact reader: an engine param is a number, and the language types no param (`any`), so digits past 2^53 − 1 read as a
  bigint would reach the engine as one. Raw data is always a held asset, deduplicated by its hash; inputs the engine
  marks not serializable (`read-file`, `import-string`, `import-json`) follow `config.session.unsavedInputs`.

### Runtime

The engine's tree is the truth for `data`: serialized at save, built at open (`setSnapshot`, new versions so every cell
is rebuilt). Between the two nothing is mirrored. The placeholders are a checkpoint level (`placeholders`): an undone
open takes them back.

### Opening

Every source through `session.open` (`file`, `data` or `url`: exactly one, `struct.session.source`; storage and server
are not here yet, `struct.session.unsupported`). Read: the bytes bounded (`checkRawSize`, an archive's MessagePack entry
too), sniffed (zip, MessagePack, text), JSON scanned before parsing (held JSON too); a v5 file translated. Then, before
anything changes: the tree's bounds, the step count, the version (a newer major `struct.session.newer`), the validation
(any error but an unknown kind: `struct.session.invalid`), the hosts of every location it reads (its URL assets and
plain-string `url` params) asked once (`fileScope`). **Its reads are the file's**: the build runs under
`runs.narrow(fileScope's answer)`, or `{ origin: 'file' }` with no location or no security part, so every cell it makes
reads as `file`. Applied in order: component options and interactivity, each by its own params (`session/options.ts`,
`values/fitted.ts`: an unknown item dropped, one it does not say its default; a step's alike; a part of a step of
another shape than the engine reads, its animation or camera, is left out of that step, `struct.session.step-part`), the
look, behaviors (`struct.session.unknown-behavior`), data, the story, the view. A node of a kind the composition lacks,
one whose held file is missing (`struct.session.missing-asset`) and a cell that fails to build
(`struct.session.cell-failed`, removed from the engine's tree, unless its feature keeps it in place,
`FeatureSession.keepsFailed`: a document's, which the next update tries again; or it is a query left out for the others
of the load, Security › Bounds: Retry runs it alone) are placeholders with their subtrees, saved back unchanged; nothing
made at all, kept failed cells or not, fails (`struct.session.nothing-made`, naming the first cause). The engine's
transaction reverts for a cell that failed: the open keeps its own (`keepErrors`), an enclosing group's failure stays
one. The report: `{ opened, cells, placeholders, failed?, issues, missing? }`, `failed` those that stay in place,
`missing` both by name with why (`isRead`: a read failed, opening again may do). The message names them ("Opened without
1CRN (…)"), a load's too, and with none says the first issue.

### Archive

`.molsx`: a zip of `session.json` (or `session.msgpack`) and `assets/<id>`, binary and compressed files stored; `.molsj`
the tree alone (held files dropped, `struct.session.not-held`). Held bytes are written once: by their hash, the bytes
compared on a hit; a file read at save whose bytes another asset holds is a `copy` of it. A URL asset's request headers
and body are not saved (`config.session.keepRequestHeaders`, off: they carry secrets; `struct.session.request-dropped`).
Nor is a `user:password@`, of an address or in a text, and the save says so (`struct.session.password-left-out`); an
address with an access key is said (`struct.session.access-key`, plugin › Security › Redaction). So is what the person
read that a file may not, the private network's: opened, it is not read again (`struct.session.not-read-again`).
`config.session.form` `auto`: an archive when a held file exists. Encoding JSON, MessagePack when a column passes
`config.session.inlineMaxBytes` (`auto`). An archive past `config.session.maxHeldBytes` fails naming its largest files
(`struct.session.too-large`). A story whose animation frames would be more than an open reads
(`config.security.bounds.sessionBytes`) fails the same way, before anything is written (`framesSize`: counted as it is
written, no text made): each frame is a whole scene there, though in memory they share nearly all of it. So does a whole
tree larger than that. The files of an `.mvsx` that a step (its `source`) or a cell is of are held whole, each asset
with its `address` in the archive, and open under it (`SessionArchives.hold`); an archive that is not in the session has
nothing for its steps. Why: its sounds and pictures come along, those a later edit names too. Read within the archive
bounds, its central directory first.

### Snapshots

- **The list is the engine's** for now (its owner until the MolViewSpec runtime has a port): `plugin.models.snapshots`
  (`steps`, `current`, `playing`, `transitionPlaying`, `lastRemoved`; the current step's transition read only for a
  playback bar: `transitionTime`, `transitionDuration`, `transitionFrameMs` in ms, 0 without one, `transitionLoop`)
  reads it again after each engine update (`followEngineList`), a step the engine shows itself (one with no data makes
  no update: `followEngineApplied`), after a session is opened or cleared (its scene may be empty: no update) and after
  each of its commands; an entry without a key gets `step-<n>`, a later one under a key taken `<key>-<n>` from 2 (a
  `#key` link goes to the first), so each is reached. A step's picture is read on demand (`image(key)`: its asset's
  file, none without one), never kept in a step's row.
- **It goes with its scene**: the list is no part of a step, but a scene replaced takes it away and brings it back
  (plugin › History, A scene replaced; the engine manager's `keep()`).
- **The story's name** (`title`): what the document that brought it says (`metadata.title`), as plain text. Steps
  appended to a story that has one leave it; another story and a list emptied take it away. A session holds it as its
  own `title` (a save given another title holds that one), and one opened gives it back. Why: a page that tells the
  story says what it shows.
- **The story that comes** (`coming`: `title`, `steps`, `first`): a document read whose first scene's files are still
  being read; none once it shows, failed or was stopped, and none for steps appended. Why: a page tells the text at
  once, seconds before the scene.
- **The step asked for** (`asked`): its key from the asking until its scene is there, or it is given up; the last one
  asked for wins. What tells a step (its text, its place in the list) reads `asked ?? current`, what is of the scene
  `current`. Why: a press is answered at once, though the step's file takes seconds.
- **What of the step shown is not there** (`missing`: `what`, `why`): the topmost cells that failed; the same story
  loaded again asks for them again. Why: the scene lists what was made; a file that could not be read made nothing.
- **A picture a description names** (`picture(src, { held? })` → `{ blob, pixels }`; `features/snapshots/picture.ts`, a
  chunk of its own): its own data URI, a file of the story's own archive (one it lacks is said), else read whole through
  the policy as origin `file`, at most `config.markdown.maxImageBytes` (32 MB), no credentials. `held`: no address read;
  `hasPicture(src)` says whether one is needed.
  - **Known by its bytes** (core's `imageHeader`; a drawing by its `<svg>`), typed by them; anything else is refused.
    Why: a `blob:` of a page's, opened in a tab, is a page of its origin, and bytes without a type are looked into. So a
    drawing, which may hold a script, is shown by a `data:` address, never by a `blob:` (viewer › Markdown).
  - **Its pixels before it is decoded**: at most `maxImagePixels` (40,000,000), a drawing's the rasters' in it. Why: 27
    kB can be a gigabyte.
  - **What a drawing draws before it is shown** (core's `drawingWeight`, at most `MaxDrawingWeight`): what `use`, a
    pattern, marker, mask or filter names counted each time, never less than a browser draws; one that cannot be told
    (nested entities, a circle, an animated name) is refused. Why: a kilobyte of `<use>` in `<use>` stops the page.
  - **Why not, in the reader's words**: no code or config path (the cause has them). A browser does not tell a redirect
    refused from a server that lets no page read it: said as either.
- **A picture's bytes, not a permitted address**: a browser does not say where an `<img>` was redirected to, so an
  address judged could still end in the private network; a read refuses the redirect. The cost: a server that lets no
  page read it (no CORS) shows no picture, a link with why. Not seen from a page: a public name that resolves to a
  private address (the read is asked, and answered only by a server that allows the page).
- **A step** keeps its key, title, Markdown description, duration, picture, the levels it includes
  (`config.snapshot.include` on Add), its structures' numbers (`numbers`, by their ids; Scene › Numbers) and its
  content: a patch over the session's `data` level, or a full state past `config.session.fullRatio` of the base
  (`config.session.stepForm`); the rest of the engine's snapshot in its `engine` record, what its canvas says there as a
  look (Canvas › Look and device); a transition's frames with their data as data levels. Read back are the fields
  written alone (`EngineFields`, a transition's and a frame's), by name: a canvas, its context or a behavior tree there
  is not applied, and behaviors change by the session's `behaviors` level only. A patch whose base moved is stale
  (`struct.session.stale-step`, retake it). A step that keeps a camera keeps v5's camera transition (`cameraMs`: how
  long the camera eases into it, v5's `animate` and its duration, 250 ms by v5's default; 0 jumps, written `animate`
  over 0 ms: the engine's `instant` passes no duration and its camera reset eases 250 ms; a step without a duration, an
  older session's, shows that default): `snapshot.set-camera-transition { key, ms }` (0–10,000; a step without a camera:
  unchanged, said). Why: the person sets how a story moves between views (the author: "the camera eases from one to the
  next").
- **Commands** (`snapshot.*`, all `view`): list edits are saved, not undone; `set-key` renames `#key` and
  `apply-snapshot=` links in every description in the same edit; the last removal restores within
  `config.snapshot.restoreMs` (the plugin's: a headless plugin decides "too late"; a viewer writes its one restore time
  into it), and a new step's key is never the restorable removed one's (its restore would repeat it); a removal no
  longer restorable (a newer one, its time passed, read at the list's next change; `clear`; dispose) deletes its
  picture's asset, as the engine's remove would have; `clear` asks first. `apply`, `next`, `previous`, `play`, `stop`,
  `toggle-play`, `frame-back`, `frame-forward`, `seek` and `play-transition` are viewing and `safe`; playback's frames
  wait while the next step is still being shown (never two applied at once); `apply`, `next`, `previous`, `seek`,
  `frame-back` and `frame-forward` declare `replacesData` (plugin › Commands › Effects). A step's on-load commands are
  read through the link table, judged against the registered commands, run as `link` (a failure
  `struct.snapshot.on-load-failed`) and returned (`onLoad`); the engine's `tryExecute` never runs. None is a
  `snapshot.*`, on any step (said the same way). Why: a step that moves on by itself aborts the load that shows it, and
  two that name each other never end; a story plays by `play-on-load`, a transition by its autoplay. The step a
  document's load shows runs them once the load is over, not waited for by it (settle waits), its sound opened and not
  played (`audio.open`). Why: one that takes the lane would wait for the load that waits for it; and nobody has pressed
  anything of the story yet, but the reader sees that it has a voice. `snapshot.follow-link`
  (`{ snapshotKey?, commands? }`, view, `replacesData`, not `safe`; its body a chunk of its own) follows a visual's
  link: its step, else its commands the same way (a failure `struct.snapshot.link-failed`).
- **A step's picture** (v5's `image`): `snapshot.add { image }` or `snapshot.set-image { key, image }`, a PNG data URL
  of at most 1,000,000 bytes (`struct.session.bad-thumbnail` otherwise; empty removes it), kept as the step's asset and
  saved with a session; `snapshots.image(key)` reads it. A retake drops it (the engine's replace). The plugin takes no
  picture itself: the view's is the viewer's (viewer › Snapshots), a headless caller gives its own.
- **Play on load** (v5's `playback.isPlaying`): `session.save { playOnLoad }` writes `play-on-load` on the story; a
  session that has it plays its story, from where it is, once `session.open` is done (two steps or more); a v5 state
  saved with its play on load translates to the same. Why: a file opened from a URL plays as the one it was made as.
- **A step's transition** (v5's frames, each a state of the data and the camera with its length):
  `snapshot.add-frame { key, durationMs? }` makes the scene as it is a frame (the first makes the transition),
  `snapshot.edit-transition { key, autoplay?, loop?, durations?, remove? }` sets autoplay and loop, each frame's length
  (one per frame) or removes a frame (`durations` each 1 to 600,000 ms; the last frame removed takes the transition
  away; a transition holds at most 100 frames, `add-frame` past it is `struct.snapshot.bad-frames`; a frame's state is
  the data without transient cells; `struct.snapshot.no-transition`, `struct.snapshot.bad-frames`);
  `snapshot.set-transition` stays the whole object's. `SnapshotStep.frames`, `autoplay` and `loop` read it.
- **The story's keys are its commands' own** (`shortcut`; plugin › Keys): ← → `previous`, `next`, global (the author,
  2026-12-29: after a click on the Story panel's text they did nothing; a part that uses arrows keeps its own); the
  others in the scope `canvas`, as Space scrolls a panel: Space `toggle-play` (what plays stops; else the story plays,
  or a one-step story's animation from its time); `,` `.` `frame-back`, `frame-forward` (the animation a
  `transitionFrameMs` back or forward through `seek`). A key with nothing to do (no animation, no story) is refused and
  goes on as a `key` event; the keys behavior's table changes them. Why command keys, not a key behavior of the
  feature's: a nearer scope's key behavior takes its keys before the keymap and is said to shadow it (B-5), and Help
  lists the keymap.
- **Playback and transitions step on the clock port** (`StructFeatureContext.clock`), never the host's timers: a step
  shows for its duration (else the list's delay), the list wraps as the engine's does; a transition shows the frame its
  time falls in, from `play-transition`'s `from` (at the end of one that does not loop, the start). **Every transition
  is the model's, whoever started it**: one that autoplays plays on the clock when its step shows (never the engine's
  timers) and keeps the story playing; one the engine started (a snapshot it applied outside `apply`: a document's load)
  is stopped and played on the clock from the start (`adoptEngineTransitions`); `autoplay` off (`setAutoplay`, a viewer
  under reduced motion) shows the step at the transition's start, waiting for its play; `seek` holds to the length and
  stops what plays (a scrub took over). The step being shown is a settle source; one that fails stops playback
  (`struct.snapshot.apply-failed`). Playback's steps are shown outside a command (no transaction, the redo list kept).
  Each reaction is one named function (`followEngineList`, `playbackTick`, `transitionTick`).

### Extensions

A feature's `session` (`FeatureSession`): `transformers`, `kinds`, `translate` (v5 translators by v5 id), `late` (Data).
The built-in features' are read at creation; an extension's (eager, loaded or mounted) join while it is active
(`SessionContributions`), and the language is built again when they change. Opening checks the tree's bounds, its step
count and its version first (a refused session loads nothing), then reads its kinds: a kind a lazy stub declares
(`stub.session.kinds`: its loaded part's transformers and its formats' cells, checked when it loads) loads its owner
before the tree is checked (EC-140); a v5 file's transformer ids that a stub declares (`stub.session.v5`) load it before
the file is translated, with its translators (EC-160). An owner that fails to load leaves its nodes placeholders (its
failure in the log); a kind with no owner is a placeholder (`struct.session.unknown-kind`).

### MolViewSpec

Its loader fills the engine's list, which the story follows (plugin › Loading › MolViewSpec). A MolViewSpec held in a
session is read as the session's: its URLs through the policy with the open's narrowed origin.

### v5

`translateV5(file, { translators, transformers, commands, files })`: pure, never writes v5. The base entry (the current,
else the first) is `data`, the scene and the view; every entry of a list is a step (a patch over the base where small,
its animation in its `engine` record); the behavior tree's settings that differ from their defaults are `behaviors`
(behaviors this process lacks: `struct.session.v5.unknown-behavior`); `download` and `read-file` get `asResponse: false`
written. URL assets are read again; a `.molx`'s held files kept, a `.molj`'s missing
(`struct.session.v5.missing-asset`). Said once each: `struct.session.v5.unknown-transformer` (ids with counts, their
subtrees dropped), `.partial-camera`, `.unknown-link` (description links and on-load commands whose command is not
registered), `.dropped` (focus, selection bundles, host state, the device settings, look settings the viewer lacks, the
animation of a one-entry file).

## Presets

The `look` feature (`src/features/look/`): `plugin.models.presets`, the registry. A preset is data out: a pure
`build(facts, values)` returns `repr` nodes (components written as queries, with their representations), so it previews,
diffs and tests in Node with no engine. `StructureFacts` (`src/models/look-facts.ts`): counts, polymer gaps, entity
kinds, carbohydrates, polymer units, whether it is one model of a PDB entry (its id a PDB id), a confidence score
(ModelCIF's local metric values, a metric declared local, an AlphaFold DB `AF-` entry), the first model's experiment
(X-ray, NMR, a density map: the engine's reads of its methods) and source format (`sourceData.kind`: `CCD` a chemical
component), the longest entity sequence of each polymer kind (`polymerLengths`: protein, nucleic; a membrane is placed
around a protein chain of 15 residues or more), the first model's mmCIF categories (`categories`: an annotation the file
carries, NtC steps or partial charges, as an extension's `isApplicable` read it), the space group, the size class by the
configured thresholds; computed once per version of the structure's node. The catalog: `auto`, then the ported presets
(`empty`, `atomic-detail`, `polymer-cartoon`, `polymer-and-ligand`), then the engine's wrapped ones, then a
`Look.with({ presets })` host's and the composed features' `presets`; `config.presets.omit` leaves ids out. The minimal
spec composes `Look.with({ wrapped: false })` (the pure catalog only). The hierarchy presets (`default`, `all-models`,
`unit-cell`, `supercell`, `crystal-contacts`, `crystal-symmetry`) are a load's: a hierarchy id on a loaded structure is
`struct.preset.not-applicable`.

### Apply

- `structure.apply-preset({ target?, preset, params?, mode? })` is one undo step: a `group` joined by the run's own
  signal (the manager's, `options.signal`), composing `component.remove` for what the mode replaces, then writing the
  result. Why a group: a preset is a lane command composing others (plugin › Commands, Running from a host).
- Modes: `keep-mine` (`config.presets.applyMode`) replaces only the components a preset made: those tagged `preset:`,
  and those carrying the engine's preset mark (`structure-component-<key>`: a load's representation preset), so a load's
  look is replaced, never drawn twice. A preset's component holding the person's own representations (untagged) stays
  with them (EC-252): only its preset's representations go, and the new result's component of the same target is written
  into it. `replace` replaces all components; `add` adds beside, a same-named component labelled "(2)". A preset with
  `adds` always adds.
- Every node a preset makes carries `preset:<id>` and `preset-params:<hash>`; the structure carries `appliedPreset`
  (`struct:applied-preset:` tag: the id, the params as passed, a rule's `chosen`; read by `presets.applied(structure)`):
  kept in the tree, so undo and a session keep it.
- A component that resolves to nothing is dropped, as the engine's presets drop theirs; a representation type or a color
  theme not composed is skipped with `struct.preset.missing-type` or `struct.preset.missing-theme` (auto's quality theme
  without its extension). A preset whose `applies` refuses is `struct.preset.not-applicable` with its reason; a failure
  at any point (after the removal, partway through the write) leaves nothing changed (`struct.preset.failed`, or the
  failing code).
- **Ids** are letters, digits, `:`, `_` and `-` (an extension's `ext:<name>`): the command menu's Preset rows are
  `structure.apply-preset.<id>`, whose key takes no dot, so a dotted id is in the catalog but never in the menu. A
  renamed preset keeps its earlier ids as `aliases`: `presets.get` resolves them (a session's applied preset, a load
  naming one), never listed.
- **Offered** (`offered(facts)`, optional; `presets.offeredNow`): where the menu offers it, greyed elsewhere with its
  reason, while it still applies when asked (a load, a host's run): for a preset whose `after` judges each structure
  itself (an annotation's service keeping the look where it has nothing). Why apart from `applies`, which refuses: a
  load of several structures, one not covered, must not fail.
- **After its nodes** (`after(structure, values, run)`, optional): what a preset does past its nodes, in the same group,
  through `run` (commands by id, their results read to decide the next; a lazy extension's first run loads its part). A
  run that fails fails the apply, nothing changed (a group is all or nothing). Not in a dry run or a preview. Why: v5's
  annotation presets (Assembly Symmetry: the axes and the cluster coloring) do more than nodes, and a lazy extension's
  stub declares them as pure choices plus commands, with no engine code at the start.
- A dry run (pure presets) answers a `SceneDiff` in one form of id: `<structure>/<component label>` for what goes and
  what comes, and the structures changed.
- The step is labelled "Preset: <title>": a run may name its step (`StructCommandReturn.label`; plugin › Commands ›
  Runner), else the command's title.

### Auto

`auto` is a rule (`choose`), not a build: small, atomic detail with carbohydrate symbols; medium, polymer and ligand
when residues per polymer gap exceed `config.presets.auto.gapRatio` (always with no gap, as the engine's), else atomic
detail; large, polymer cartoon; huge and gigantic, coarse surface, or `auto-lod` for a mesoscale model. A choice not
composed falls back to polymer cartoon. A model with a confidence score is colored by
`config.presets.auto.qualityThemeName` when `qualityTheme` is on (and the theme is composed). `appliedPreset` records
`auto`, not its choice.

### Saved

A saved preset is a data preset (`SavedPresetData`: a title and components as queries with their representations' types
and themes), a `StructPreset` whose `build` instantiates them, in the Saved group. The person's are items of the
`presets` store (plugin › Persistence › Stores), read at creation; the app's are `config.presets.saved`.
`preset.save-current({ target, title })` writes the structure's components whose targets generalize (a keyword, `all`, a
MolScript query) and says what it did not keep (`struct.preset.not-kept`); `preset.remove-saved({ id })` forgets a
person's. Both are storage, not the document: effect `view`, never undone.

### Wrapped

Until ported, an engine preset (protein and nucleic, coarse surface, molecular surface, illustrative, automatic detail,
mesoscale) is a `StructPreset` with `wrapped: true` and no `build`: a static stub (id, title, group, description) with
no engine import. Its provider and registry entry load on first apply (`import()`) and are registered then (the engine's
`register`, taken out at disposal); why: the minimal bundle carries none of them. It applies for real inside the run
(the run's checkpoint is its undo); the components and representations it made under the structure are tagged as the
preset's afterwards. It has no preview and no dry run (`struct.preset.wrapped`); its params are the engine's. The ported
presets' extra representation types (line, carbohydrate) load the same way on first use, and so do the surfaces
(molecular, gaussian): `representation.set` and `.update` of a type register it first (`ensureLookNames`), so the Scene
inspector's type strip offers them before any preset ran.

### Menu

The `look-menu` feature (`features/look/menu.ts`, the default spec's): the Preset and Styles groups.

- **The quick rows first**: the preset rows and the quick style rows have `order: -1` (`@molstar/ui` commands §2.3), so
  Preset opens on the presets and Styles on the quick styles, the other rows (by target, from a file; color by, palette,
  layers) below. Why: those are what a person opens the group for; the rest is the advanced part.

- **A row per representation preset** (generated, `structure.apply-preset.<id>`, made again when the catalog or the
  saved presets change): its title, its group as the caption (Saved for a saved one), its glyph (`StructPreset.icon`, a
  name of the icon registry: monochrome as every command's; a saved one's `palette`, else `sparkles`; no colored
  thumbnail: at a row's size it told nothing), its description (and "Adds beside what is there", or "Applies on click,
  no preview" for a wrapped one). Greyed with its reason where it does not apply (EC-253). A run is
  `structure.apply-preset` (a `view` that queues it: one step, "Preset: <title>"). **Its words, and Styles', are a
  reader's**: no version of Mol\*, no "engine", no "layer" ("Style a part"); a field's own names ("Asm Id", "Operator
  HKL") stay, their tip a sentence. Why: a menu is read by a structural biologist, who knows none of ours.
- **The mode** (keep mine, replace all, add) is the Preset group's shared argument, `keep-mine` by default; it is shown
  always (a group's shared argument is static), not only while the structure has the person's components.
- **The target** is a row's own param, with `ask: false` (ui's commands §2.1): picked, it runs at once, on what the menu
  was opened for (a family's target, offered to every row: ui's commands §2.5), else on the current structures. A script
  gives it as it gives any argument. Why the menu's: the scope is navigation, the app's; no view writes a plugin model.
- **The preview** (`preview.ts`, pure presets only, `config.presets.preview`, **off by default**: the author found the
  live preview confusing, so the menu is a plain command bar, a preset run on pick; the code stays behind the flag): on
  a row's rest the result is built (a dry run), its empty components dropped, and shown as a transient overlay: the
  result's representations made beside the state tree, all built before any is added to the canvas, the components the
  mode replaces hidden (each restored to its own visibility after); taken away when the highlight moves, the menu
  closes, a run starts, another preview comes, or the plugin goes; never a commit, no step. A representation that fails
  to build is disposed with what was made. Each part is built as applying builds it: a child of the structure (its
  `root` the structure's, so the root's properties, a cartoon's secondary structure, and the `auto` quality are the
  applied one's), the type's and the theme's properties attached as the state's representation transform attaches them.
  Why: a part made a structure of its own had no secondary structure, and every cartoon previewed as a coil's thin
  trace. Its ports (the canvas, how a representation is made, the time: the clock port's) are the engine's, a test's
  stand-in. The dry run and the draw together within `config.presets.previewBudgetMs` (200 ms), a type's first build not
  counted (its code, caches and pipelines, once per plugin: a small structure's first preview is not coarse for coming
  first): past it the preview is skipped with its reason, never drawn late, and the row's count says so next time (by
  preset, structure and version). Coarse only past `config.presets.previewCoarseAtoms` (20,000, the previewed
  structures' atoms together: under it a build at the applied quality takes milliseconds): a draw over the budget there
  is drawn once more coarse on a budget of its own (a few quality steps down: `higher`…`medium` to `low`, `low` to
  `lower`, never the lowest, a cartoon's flat trace; none where it applies one that low), and coarse at once next time
  ("3 components · coarse preview"); over it even coarse, "No preview: over 200 ms, even coarse"; under the gate, "No
  preview: over 200 ms"; a dry run alone over it, "No preview: its dry run over 200 ms". Why not
  `config.themes.preview.budgetMs`: that is a strip's slice per frame (4 ms), and a representation's build cannot be
  sliced. A change of the group's mode while a row rests draws its preview again in the new mode (one session: the
  browse's clear still takes it away). The count ("3 components") and the preview skip a structure past
  `config.preview.maxAtoms` and say so ("No preview: 1,234,567 atoms, over the 500,000 bound"): no dry run of a huge
  structure per hover. `models.lookMenu.preview` says what is previewed, or why not. The manager's preview port is
  `features/look/preview-port.ts`.

### Styles

- **Quick styles** (`structure.apply-style { style }`, one step; rows `structure.apply-style.<id>` with thumbnails,
  `thumbnails.ts`'s painter, a chunk loaded at the feature's init): `default` (lit; the engine's occlusion, shadow and
  outline: v5's Default), `illustrative` (light ignored, outline and occlusion on with v5's params unless on already,
  shadow off: v5's Illustrative), `stylized` (lit, outline and occlusion). Each is the look's `ignoreLight` (`look.set`
  with `reset: ['ignoreLight']`: a representation's own value goes too, v5's) and the canvas's effects (`canvas.set`) in
  one group; unchanged only while nothing differs and no representation has its own light. A preset row applies the
  style applied last again after it, as v5's quick styles.
- **Wiggle** (`representation.wiggle { target?, mode, scale? }`, one step; v5's Procedural Animation; `scale` is
  Amplitude in the menu, shown with Uncertainty, which alone reads it), on the target only: `dynamics` sets the look's
  animation (speed 7, amplitude 1, frequency 0.2) and removes the wiggle layers; `uncertainty` sets the amplitudes to 0
  and adds a wiggle layer `{ uncertainty: scale }` per structure, compiled as v5's (`features/look/wiggle.ts`): an
  atom's B-factor, a coarse sphere's RMSF, normalised on the structure's own range, in 256 levels, an entry per level
  over the target's atoms (the compile's `LayerValueEntries`, registered by the look menu: without it such a layer
  compiles to nothing); `clear` sets the amplitudes to 0 and removes the wiggle layers, with no target every
  structure's, hidden or not. Of all of it, each mode sets the representations with a value of their own too (one a
  preset made since), their other animation settings kept; `clear` takes the engine's wiggle layers of others too (v5's
  controls, a session). `looks.wiggles`: whether anything drawn does, read from the engine's cells, so Stop sees what it
  can end. Its place is Animation (viewer › Animation), no menu group. A structure with no spread gets none, and the
  message says so. That is the whole scene's. **On a part** (a component, a representation, some of the structures) it
  is a wiggle layer over that part (1; the uncertainty; for `clear` a layer that stops it), and an amplitude the look
  had goes on as a layer per structure first. Why: the look's amplitude is every representation's and adds to a layer's,
  so a part could neither move alone nor be still among the others.
- **Every theme** (`look.load-themes`, read): the engine's other color themes registered (plugin › Themes › On demand)
  and the catalog read again (`themes.refresh()`), so a picker lists v5's whole list.

## Themes

`plugin.models.themes` (`src/features/look/themes.ts`): the engine's color theme registry through one shape
(`ThemeInfo`: name, label, category, params, applies, legend, description, needs). The look registers chain, entity,
element and uniform beside what the representations bring; residue name, sequence, secondary structure and uncertainty
load on first use (`lazy.ts`), listed before by name, label and category (applying, previewing or listing annotations
loads them). A late part reads the state as it is and a picker lists the catalog, never only what has loaded (ui dom
§7): see Catalog.

- **Applies** per structure, by the provider's `isApplicable` (a lazy extension's theme before it loads: its stub's
  `applies`, so the pickers offer it): `all`, `{ some: n }` or `none`. `choices(target)` is a form's list (a choice's
  own `when`): every-structure themes first, then some-structure ones (hidden when `config.themes.someApplicable` is
  `hidden`), none-structure ones absent. ui's params form has no per-choice `when` yet: the list is the model's.
- `representation.color-by({ target, theme, params? })`: the target's representations (a node's, the components of the
  same normalized target, or every one for `all`) recolored in one edit, where the theme applies; what it skipped is in
  the message (EC-310); none applying is `struct.theme.not-applicable` (`data.field: 'theme'`). A representation that
  failed in the commit (a theme's property fetch that rejected: PDBe's report, 503) fails the run with
  `struct.properties.failed` and the cell's error text, the previous theme put back (`commitChecked`, below).
- **Annotations** (F-ANNOT-1): `annotation.list({ structure })` lists the themes of `config.themes.annotations` that
  apply; `annotation.apply` colors the structure by one.

### On demand

`ensureLookNames(config, { representations, colorThemes, sizeThemes, volumeColorThemes })` (`features/look/index.ts`):
the names a document uses, registered through the look's registry before a loader builds what names them
(`LookRegistry.names`, resolved in `names.ts`, a chunk of its own): a lazy representation or theme, else one of the
engine's other color themes over a structure, size themes or color themes over a volume (`engine-themes.ts`; their
labels the catalog's, `choices.ts`), `external-structure` or `external-volume` over a structure (they color by another
object, which a document names; no form lists them), or a lazy extension's theme (its stub's `themes`: listed in the
catalog, the extension loaded), each once, taken out at disposal. Each name on its own: an unknown one, or one whose
chunk failed, is returned missing and left to the engine's default, the others still register. Why: one path for every
loader (MolViewSpec's names, a session's), never a loader's own registrations. `StructThemesModel.ensure(name)` takes
the same path, so `representation.color-by` colors by any of them, and reads the catalog again where the theme is not in
it (a representation brings its own).

### Catalog

Every representation type, color theme and size theme a form may offer, registered or not (`features/look/choices.ts`):
the lazy types (`LazyRepresentations`: v5's registry beyond cartoon, ball and stick, spacefill — backbone, blob surface,
carbohydrate, ellipsoid, gaussian surface and volume, label, line, molecular surface, orientation, plane, point,
polyhedron, putty; each v5's entry, a test holds them to v5's `DefaultStructureRepresentations`), the lazy and engine
color themes (`LazyThemes`, `EngineColorThemeNames`), a lazy extension's themes, the uncertainty size theme; each by the
provider's own label and category, kept beside its loader so listing loads no theme (`choices.ts`, a chunk of its own
loaded at the first form's read; a test holds them to the providers'). `scene.read-node` of a structure representation
lists them in its `type`, `colorTheme` and `sizeTheme` (`lookCatalogDefinition`: appended, their case an empty group
until loaded, the current choice always listed though it no longer applies) and names them in `pending`;
`representation.update` registers a pick (`ensureLookNames`) before its option is looked up (against
`currentDefinition`, as `scene.read-node` builds on: a cell's kept definition dates from its last update), a whole
choice taking its case's defaults under the params it carries. **Only where it applies**: an unloaded entry is listed
only when a cheap read of the drawn data says its provider's `isApplicable` holds (`RepresentationApplies`,
`ThemeApplies`, `SizeThemeApplies`: a polymer, carbohydrates, anisotropic B, B-factors, occupancy, formal or partial
charges, several frames; a lazy extension's theme by its stub's `applies`, model-archive's by its ModelCIF metrics; a
test holds each to its provider on the fixtures). A pick no cheap read ruled out that does not apply is refused in words
("Carbohydrate Symbol doesn't apply to this structure"), one whose chunk failed says it could not load
(`struct.representation.bad-value`). Why: a form built from the engine's definition listed only what was registered
then, so v5's types and most themes were never offered; offering what does not apply ("none-structure ones absent") made
a pick fail and vanish.

### Look

The look's defaults (F-LOOK-1: hydrogens, quality, ignore light, material, solid surface, interior, animation, clip,
interactions) are the engine's component options, so the engine's presets read them too. `look.set({ values, reset? })`
changes them (checked against their params, `struct.look.bad-value`): a representation on the old default follows, one
with its own value keeps it, unless `reset` names the key (its own value goes too). An override is read from the
representation's params (`looks.overrides(ref)`, F-LOOK-2), never stored apart; `representation.follow-look { ref }`
makes one follow again (its own values go, one step). The options are a checkpoint level (`look`): undo restores them.
`look.reset` returns to the options at creation; `look.get` reads them.

### Layers

- A style layer (`color`, `transparency`, `emissive`, `substance`, `clipping`, `wiggle`: v5's per-group wiggle, 0 to 1
  or `{ uncertainty }`; no size: the engine has none) is a target (a query, never atoms: a bundle is written as one,
  below), a value and an optional component scope. A live target is read when the layer is made and kept as its
  expression; the live selection ("Color [selection] [red]", the Selection panel's and bar's sentence): each structure
  holds its own part, never another's (its address when it reads back, else its atoms as that structure's expression;
  EC-274 colors), one layer per structure, one step; an empty selection is `struct.selection.empty`. The conversion is
  the selection model's (`layerTarget`), so the minimal plugin, which has no selection, never carries it. Exact atoms (a
  bundle: a pick's, `scene.pick`, the atom menu's target) are written the same way, each structure's atoms as its own
  element-level expression (the target reader's `asQuery`, one place for every layer and `representation.hide`); a
  bundle never reaches a layer. A text only the target reader compiles (an address, PyMOL, an extension's keyword) is
  kept as its expression (`heldSelect`): layers are compiled again at every update without the reader. A structure's
  layers are kept in order on its cell (`struct:layers:` tag): undo, a checkpoint and a session restore them with the
  tree. `types` (v5's "representations") keeps a layer to representations of those types (sorted, once each; none or
  empty: every type), part of its place. `looks.layers(structure)` lists them with their ref (`<structure>/looks/<id>`)
  and whether the target matches anything (EC-313: one that matches nothing stays, marked) and where it is (`where`: its
  atoms as an address of a few ranges, else their count; read when asked; the address is the selection model's
  `addressOf`: without the selection, the count).
- `representation.color({ target, color })` is a color layer. A layer of the same place (normalized target, scope, kind)
  replaces the old one's value (`config.themes.layers.samePlace`) where it is, unless a later layer of the kind lies
  over some of its atoms: then it goes last. Why: the last said wins, by a command and in the panel alike. A layer that
  then lies wholly under the new one goes in the same step: its atoms, `types` and scope all in the other's, in the
  whole models too, and both told by what lasts (ids, entities; not a distance, a B-factor or a secondary structure,
  which another frame or model moves); not one a slider has open, nor a hide under a person's transparency or the other
  way round. Why: seventy residues painted one by one, then the chain, are one layer to draw and to list. So taking the
  later one away shows the bare look; an undo has them all again. `update-layer` (a slider's) stays where it is, and
  says what lies over it where nothing of it shows. Within a kind later layers win, kinds stack; `clear` removes earlier
  layers of its kind. `clear-layers` with a `kind` and a target takes that kind off those atoms (in `types` alone): a
  layer that lies in them goes, one that reaches past gets a `clear` over it. A new theme leaves the layers (a person's
  paint, as in 5.x), and `color-by`'s answer says that they lie over it; a script's theme clears them first (its last
  line wins). `looks.colorsOver(target)` counts the colors that show over what a target's representations draw (one
  cleared there not), for whoever offers the way out beside the coloring. `add-layer`, `update-layer` (coalesced),
  `move-layer`, `remove-layer`, `clear-layers`: one step each. Its message names what was styled: the live selection by
  its words (Selection › Words: "Colored ILE 10 A (8 atoms)", "Added transparency to A 10–12 · 3 residues", "Colored SER
  12 A · 2 atoms"; beside other kinds its atoms' count, in atoms when one atom or picked at the element level), another
  target by what it came to ("Colored A:45-60, 129 atoms, in 1CBS"). One that matches nothing anywhere is kept and said,
  in the message and as the warning `struct.target.nothing`, with the chains there are where it names one. Why: the
  status says what the person changed, not where it is kept, and a wrong chain id read as success.
- Compiled into the engine's layer cells from bundles, one per representation and kind (tagged `struct:layer-cell`;
  another writer's cells are left alone), each target resolved on the structure's root; only what differs is written.
- **Re-resolution** (`layerReresolution`, a reaction a behavior will own): at the end of every lane run (a commit or a
  group), inside its transaction and step (the runner's `runs.finish`), the structures whose object, representations or
  layers moved since their last compile are compiled again; so a switch or a representation added gets its layers in the
  same undo step. Compiling what is compiled writes nothing; nothing compiles outside a run.
- Past `config.themes.layers.maxPerStructure` layers: `struct.layer.many`, a warning, never a refusal.

### Palette

The scene's palette is a checkpoint level (`palette`), a saved session's `palette` level (with `scene`; a value that is
no palette opens as the legacy one): `default` (the `many-distinct` list), `standard` (each theme's own, the earlier
Mol\* one), `colorblind` (Okabe-Ito), or a list of colors. `representation.set-palette` is one commit re-coloring every
categorical theme (a theme whose params have the engine's `palette` choice); a preset's and `color-by`'s categorical
themes draw from it. A new (or cleared) scene starts with `config.themes.palette.default`; a session with its scene and
no palette (v5's, an older save) opens with `config.themes.palette.legacy` (`standard`, EC-316); one saved without
`scene` leaves the palette as it is. Why: its themes' colors were made without the scene's palette; a session without a
scene says nothing of it.

### Several structures

Which model, structure and chains of the scene each is: `Model.Index`, `Model.AsymIdOffset`, `Structure.Index`, read by
`model-index`, `structure-index` and `chain-id` (so by `element-symbol`'s carbons): a further structure's chains go on
in the palette. The engine's `StructureInfo` gives them, composed by the Scene feature, so every composition has it.
`trajectory-index` reads the file's frame and needs none. Why not the structures' numbers (Scene › Numbers): those are a
person's names, given once a run ends; a theme needs its place before the first picture, and by model.

- **Before the pictures** (`structureNumbering(engine).isEarly`): each root gets its places as soon as it is made, not
  at the end of the update as in v5. Why: several made in one update (a session, an Undo) are colored as if loaded one
  after another.
- **Kept**: an update of a structure keeps its places, a removal moves no other's, and one that comes back by its ref
  (an Undo, a view saved here) has those it had, where they are free. One that a preset makes again under another ref
  (`structure.apply-hierarchy`) takes the place of the one it replaces. A session keeps them (`palette-places`) unless
  an open gives the same anyway.
- **A published MolViewSpec document as in v5** (`State.UpdateOptions.isPublished`: a load, an update of an app's
  document, a story's step; an option of the update, not a switch of the plugin. Why: steps asked for at once overlap,
  and one's switch was put back by the other): places at the end of the update, so what is drawn in the update that
  loads several is all colored as the first, and what is drawn later goes on in the palette. Why: published stories look
  as they were made. Which pictures were drawn before their structure had a place is kept, by their transform's version
  (`asFirst`; a session's `as-first` items), so an Undo or a session draws each in the colors it had. Not so with
  `structuresApart` (loading.md, A document of an app). A session of a document's structures apart always says their
  places; one that says none (of before they were kept) opens as the document does, all as the first. Structures apart:
  parts, and a builder given to a mount, have no published look to keep.
- **No walk for each**: the places are counted as the roots come and go, the max is set on all once an update ends. Why:
  a walk of the roots for each new model made a thousand of one update take seconds. The pictures drawn as the first are
  kept without their data (a weak reference): what is removed is let go.
- `chain-id`'s legend says the colors its chains have, not the palette's start.

### Legends

`lookMenu.legends` (the `look-menu` feature's, `features/look/legends.ts`): one legend per color theme and params the
visible representations are colored by (a node and its scene ancestors shown), in the order first met, with the
structures and the representations it is used on; uniform has none, nor a legend with no entries. Computed on read,
again after the engine's data changed. Why the plugin's: the theme's legend needs its provider and the structure: the
plugin gives colors, the view draws.

**Only what is drawn, one source** (`features/look/drawn.ts`, installed by the `look-menu` feature as the themes'
`setLegendCut`: the minimal spec carries none and gives the theme's table as it is; why: the minimal bundle's bound):
`ThemeInfo.legend(target, params)` is a legend's only source, read by the corner (`lookMenu.legends`, with `drawn`: its
representations) and by every theme help (the inspector's, with `drawn`: its representation; Color by's, the structure).
Without `params`, the theme as color-by applies it: the scene's palette (`withPalette`), so a swatch or a help reads the
colors a click gives. `ThemeTarget.drawn` names the nodes whose data is drawn (a representation's source structure, a
component's); without it, or while none of them has data yet (not built), the target's structures. A table by element
(`element-symbol`) lists the elements of that data (once per structure), the common ones first (C, N, O, S, P, H), then
the table's order; a table by chain (`chain-id`) its chains, keyed as the theme keys them (`auth` or `label`; an entry
naming several, a palette wrapped, keeps those drawn); other tables and gradients as the theme gives them. Why one
source: a cut made where one view aggregated (the corner) was missed by the next view that read the theme (the help
listed the periodic table again); a legend says what is drawn, never the periodic table. A table's entries are in the
theme's words (`entryWords`, after the cut to what is drawn, by the table's keys): a key of the theme's color map params
(secondary structure's `alphaHelix`, molecule type's `water`) reads as its param's label, else as every form names it
(ui's `nameToLabel`: "Alpha helix", "3-10 helix", "DNA"); a camelCase key or the theme's own name as its entry
(uniform's) in words ("Uniform"); an entity key (`<id>|<serial>`, entity id's and illustrative's) as its entity ("Entity
1", "Entity 1 (2)" for a later source); keys in capitals (elements, residues) and other keys stay. Why: a legend speaks
as the form that edits those colors, and never shows a raw name; a lower case key alone stays (a chain's id may be one).

**A representation's legend** (`representation.set-legend { ref, show? }`, toggled without `show`): its legend shown or
hidden on the canvas; effect `view` (no undo step), held in `lookMenu.hiddenLegends` for the plugin's life, never saved,
never pruned: a removed representation's entry stays, so an undone Remove brings it back with its legend hidden (a ref
never names another node, and the set holds only what the person hid). A hidden representation adds nothing to
`lookMenu.legends` (its theme's legend over the others' data, or none). A shown one is also in `lookMenu.shownLegends`,
its legend over its own data alone in `lookMenu.ownLegends`: what a view draws while the others are off (`resetLegends`
empties both: a view's Show or Hide legends). Why a view setting, not the scene's: what the canvas shows beside the
picture, like `view.legends` (all of them, the viewer's) and `sequence.set-legend`.

### Previews

`themes.preview(structure, theme)`: the colors a theme gives at most `config.themes.preview.maxElements` elements of the
structure, one every `elementCount / maxElements` in unit order (no index of the elements built), computed headless off
the frame: past `config.themes.preview.budgetMs` it yields before going on. Cached by the node's version, the theme, its
params' hash and the palette (`config.themes.preview.cacheSize`, least recent dropped). A theme that attaches custom
properties, or a structure past `config.preview.maxAtoms`, gives a placeholder, never fetching for a preview (EC-312).
`choices(target)` and `applies` take the structures a `ThemeTarget`'s own `target` touches when it names one.

## Markdown

`readLink(href, { commands, linkCommands, focusRadius })` (`src/features/snapshots/links.ts`, no DOM): `#key` a step,
`https:` or `http:` a page (pressed by a person, a new tab), `!k=v&…` (URI-decoded; a part encoded whole, `k%3Dv`,
decoded before its split, as the engine reads it; a malformed escape `unknown`) an engine action through the link table,
each event (`click`, `enter`, `leave`) its commands: `apply-snapshot`, `next-snapshot`, `play-snapshots`,
`stop-animation`, `play-transition`, `center-camera`, `focus-refs`, `highlight-refs` (channel `link`), `query`
(highlight on enter by default, focus on click with `action=focus`, radius 3 Å), the audio actions,
`cmd=<id>&<param>=<text>` (enter and leave only for `highlight.*`). A command not flagged `safe`, or not registered,
makes the link `blocked` with its reason (plugin › Commands › Links); a key with no row is `unknown`. Where the Focus
feature is not composed, a focus is `camera.frame` on the same target. Refs are scene node ids or the names of a
MolViewSpec file's nodes (`snapshots.placesOf`: the structure or component of the node, of what is drawn the component
it is drawn of), looked for as the link runs; one link's `highlight-refs` and `focus-refs` both count.
