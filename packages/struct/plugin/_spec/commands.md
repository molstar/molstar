# Struct\* plugin: ports, models, commands

Part of the specification indexed in [README.md](README.md).

## Ports

The defaults are Node-safe: nothing of `src/engine/` imports the DOM.

| Port      | Default                                                                                                                                                                                                                  |
| --------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `assets`  | a new `DefaultAssetManager` per plugin, disposed with it; a host's manager passed through (`disposeWithPlugin: false` kept); wrapped by the read seams (`AssetReadSeam`: the security feature's policy-checking manager) |
| `storage` | `memoryStorage()`: in memory for the run (`keepsBetweenVisits: false`), values copied in and out as JSON                                                                                                                 |
| `clock`   | `manualClock()`: `now` is `performance.now()` (`{ now: 'frame' }`: the frame time); frame time starts at 0 and moves only by `step(ms)`, which runs the frames asked for before it, once each                            |
| `files`   | `bytesFileSink()`: `save` resolves with the file, nothing is written                                                                                                                                                     |
| `canvas`  | none; `headlessCanvasHost()` on request, importing `@molstar/engine-headless` and the native `gl` only when a view attaches                                                                                              |
| `media`   | none: `audio.*` is blocked, `struct.audio.unsupported` (EC-366); the DOM host's plays through an `HTMLAudioElement` (plugin › Models › Audio)                                                                            |

- **The clock drives the engine's loop** (`EngineLoop`): a frame asked for runs the loop's `tick` at the clock's frame
  time, synchronously, and asks again while the canvas has work or a state animation runs. The engine's own loop (the
  global animation frames) is never started. Why: tests and exports step frames deterministically.
- **An idle canvas given work asks for a frame**: the attached canvas's `wake` (a state update's representations, a
  camera move, a resize) and a state animation's start (the bridge's `canvas` events) ask the clock for one. Why: no
  other frame comes; without it a snapshot step's scene waits for the next settle.
- **The held clock** (`engine/ports.ts`, `holdableClock`): the port is wrapped once (`StructFeatureContext.clock`, an
  extension's `StructExtensionContext.clock`); a run that renders frame by frame (a video) takes it, `clock.hold()` → a
  stepper, one holder at a time (a second hold throws; the export lane already serializes them). While held the port's
  own frames run nothing (those asked before are dropped and asked again at the release), `now` is the held time (the
  port's `now` at the hold, rounded up to a whole millisecond: a frame time `t0 + n` is exact, EC-309), and settle
  neither lists nor drives a frame. `step(ms, signal?, { timeoutMs }?)` moves the held time, runs the frames asked for
  before it once each (the loop's tick, a story's, a trajectory's, a transition's), then waits for the features' and the
  engine's pending work without frames and without the runner's and the pointer's sources (the holder's own run is in
  flight), bounded by the step's `timeoutMs` (else `config.settle.timeoutMs`). `release()` gives the frames back; the
  holder releases on every outcome. A manual port keeps its `step`, inert while held. Why: a story and a trajectory play
  on the clock port, and stepping it is the only way they render frame-exact, the same frames on every run (EC-309).

### Storage

- **The port**: `StructStorage` is `get`, `set`, `remove`, `keys(prefix)`, optional `estimate(prefix)`, `readSync` (a
  small value before the first paint: the theme), `watch(prefix, onChange)` (another tab wrote a key) and `onLeave(fn)`
  (the page may be about to go: what waits for its debounce is written). `set` rejects with a `StorageError`,
  `struct.storage.full` or `struct.storage.unavailable`. Why: the host owns storage; the plugin imports no DOM.
- **Default: memory for the run** (`memoryStorage()`): a library keeps nothing between visits unless the host passes a
  store (`options.storage`). The in-memory storage copies values in and out as JSON, and its `MemoryStorageArea` is
  shared by the storages of one browser's tabs in tests.
- **Keys**: `<persistKey>/<store>/v<version>[/<id>]`; no `persistKey`, no prefix. One plugin per `persistKey` on a page:
  a second one fails to create (`struct.storage.unavailable`) until the first is disposed. The key (and the watch of
  another tab) is taken when the settings load, in `init`: a creation that fails before holds nothing, one whose load or
  a later feature fails lets it go. Why: two writers of one key overwrite each other.
- **Two tabs**: last write wins per key; with `config.persist.crossTab: 'reread'` the stores watch their prefix and the
  settings re-read a store another tab wrote. `off`: each tab keeps its own until it reloads.

## Models

`plugin.models` is one object, read-only from outside: `history` (`@molstar/ui`'s `HistoryModel`, plugin › History),
`log` (`@molstar/ui`'s `LogModel`, plugin › Reporting › Log), `behaviors` (plugin › Behaviors), `tasks` (plugin ›
Reporting › Tasks), `keys` (plugin › Keys), `ext` (extensions' models by id), and each feature's models by name (an
extension's under `ext[id]`). Each area adds its names to `StructModels` where it defines them (`declare module` on
`commands/types.ts`).

### Overlay

- **Committed ⊕ pending**: a read model an edit changes is composed once, here, as its committed value with each open
  transaction's optimistic value laid over at its key (`overlay`, `models/overlay.ts`; ui commands §4.8): every reader
  (a view that never heard of transactions included) sees an edit in the flush it is made, its rollback in one flush,
  and a settle to the dragged value not at all. With no key open the committed value itself (no copy); with keys open,
  only the records on their paths copied. Why: a value shown in two places is one value (the source of truth is the
  optimistic part).
- **Keys from the model's identity**, one key function per area beside its model: `cell:<ref>/<form path>` (a
  `ParamsFormModel`'s path, `type:cartoon/alpha`: a form's key is the cell's) and `cell:<ref>/visible` (`cellKey`: the
  scene's nodes, `composeCell` for a node's params), `density:<structure>/<channel>/ <field>` (`densityKey`). A view
  begins an edit through the model (`models.density.edit`, `models.scene.edit`, `models.scene.editParam`), which makes
  the key, the send and whether it is live (from its command: one that re-makes is not).
- **Composed**: `models.scene` (a node's `visible`), `scene.read-node` (a node's params), `models.density` (Volumes ›
  Streaming), `models.canvas.look` (`look:<view>/<section>.<item>`, `edit`, `committedLook`: what the engine draws, the
  checkpoint, the export and the marks read), `models.looks.layers` (`layer:<ref>`, `editLayer`, `committedLayers`),
  `models.clipping.cuts` (`cut:<ref>/<field>`, `edit`, `committed`; `clipping.list` returns it; what a cut is on, a
  choice: `live: false`, an empty set refused at its end, EC-97; how it is drawn, `drawing`, sent as
  `clipping.show-cut`'s options) and `models.move.poses` (`pose:<ref>`, `edit`, `committed`; `move.list` returns it). A
  model read by its own command reads the engine again after each engine write and each run of that command
  (`EngineRead`): an equal read keeps the value. A model kept per structure (`models.density`, `models.looks.layers`)
  forgets a structure at its removal (the engine's write naming it removed). Why: no stale entry outlives it.
- **The committed value, by name**: `models.<area>.committed(…)`, `scene.read-node { committed: true }`. History and
  checkpoints read the engine's tree; so does what decides on the engine (a hide's layers, the clipping settings' ghost)
  (committed by construction); a save waits for the open edits first (Persistence).
- **The engine reads sends, not the overlay**: the canvas follows a live edit a send behind, a `live: false` one at its
  release.

### Audio

`models.audio` (`src`, `state`: `idle`, `loading`, `playing`, `paused`, `failed`; `time`, `duration` in seconds) and
`audio.play { src }`, `toggle { src? }`, `pause`, `stop`, `close`: the `audio` feature (default spec only), transient
and `safe` (the descriptions' audio links run them, plugin › Markdown). Never in a session or a checkpoint.

- **One player per plugin**: another `src` closes the one open first; a report from a closed player changes nothing.
  Why: a narration is one voice.
- **The media port plays bytes** (`options.media`: `open(source) → { play, pause, seek?, onState, dispose }`, source
  `{ name, bytes, type? }`). The plugin reads them: `src` resolved like an image (the engine's URI resolvers: an `.mvsx`
  entry as a data URI, held already), else read through the policy as origin `file` (the security part's manager,
  `forScope`), both within `config.markdown.maxAudioBytes` (32 MB, the core config's `markdown` area: the descriptions'
  items; `struct.security.bound-exceeded`). Why: the policy and its bounds judge audio as any file's read; the port
  imports the DOM, the plugin never does. The engine's audio element is not used.
- **A resolver's output is trusted**, not judged by the policy: resolvers are the composition's (the MolViewSpec
  archive's, an extension's), never a file's; a malformed data URI fails `struct.audio.failed`.
- **No port, no audio**: every `audio.*` is blocked, `struct.audio.unsupported` (headless, EC-366). A refused or failing
  read fails the run with its code (the policy's issue reported) and leaves `failed`; a player that will not play (a
  browser's autoplay rule) fails `struct.audio.failed`, and an error the player reports later sets `failed`.
- **The states**: `play` reads (`loading`), then starts the port's player (`loading` until its `play()` resolves), then
  plays; the same `src` resumes the same way, or is `Already playing`. What was asked while it starts wins: a pause
  leaves it `paused`, a stop `idle` at the start, a close or another source drops it. `pause` while loading opens it
  paused; `stop` pauses and seeks to the start (`idle`, `src` kept), while loading drops the read; the end reached is
  `idle` at the start; `close` disposes the player and clears `src`. `toggle` with another `src` plays it, else pauses
  what plays or loads and plays what is open; with nothing open it fails `struct.audio.no-source`.
- The player is a lazy chunk (`features/audio/player.ts`), loaded at the first run.

## Commands

- **One definition** (`StructCommand`): `@molstar/ui`'s `CommandDefinition` over the plugin's context, plus `effect`
  (required), `safe`, `cancellable`, `reshapesScene`, `view`, `dryRun`, `coalesce`, `needs`, `record`.
  `run(args, ctx, signal, options)` returns ui's `CommandResult` with typed `data` and fails by throwing a coded error.
  No views in a definition. `plugin.commands` is ui's `CommandManager` itself.
- **Params are core's `ParamDefinition`**: the manager's reader is ui's `paramField` (`readParam`, ui's commands §2.7),
  and what checks values against params outside a run (settings, behaviors, a node's params) reads them the same way
  (`paramFields`). Why: the engine's params are these, and a form draws all they say. A command may give plain fields
  too.
- **The adapter** (`toDefinition`) makes each one ui's definition: `needs` folded into `when` (a need not composed:
  `blocked`, `struct.command.needs-missing`, `data.needs`; `page` is never composed headless), `run` through the runner;
  `definitionOf` finds the Struct\* definition again. A `when` that reads what no scene event tells of names it
  (`whenChanged`, ui commands §7: the camera's the views, Undo's and Redo's the history), so a button follows it.
- **A `target` param that is a free value** (a `TargetInput`) reads as the `target` format in the menu's sentence
  (`fields.target`, read when first wanted), unless the command declares its own `target` field. Why in the adapter:
  every area's target commands get the sentence at once, from the one convention they already follow.
- **A `structure` param that is text** (a structure's ref) reads as the `structure` format likewise: a loaded structure
  by its name as the scene's rows show it ("1CBS", "1CBS (2)") or its ref, its value the ref, its choices the loaded
  ones, its value read as the name in the sentence (ui's format `label`); empty is the command's own default; a name not
  loaded is `not-found`, naming the loaded ones (a ref removed since its choice: by the name it was shown by). A command
  that needs one starts at the one loaded, when one is, in the menu and in a host's run alike (the adapter's `defaults`,
  ui's commands §2.5); where it may be left out, the command's own rule says which. A host's or an agent's run gets the
  name resolved to its ref, before any menu exists too (`commands/structure-format.ts`, the formats port's base). Why: a
  ref is never what a person types.
- **A command that acts on a loaded structure says so**: `needs: ['loaded-structure']` (`LoadedStructure`), a need read
  at run time, never a composition one: while no structure is loaded it is `blocked`, "Nothing is loaded." (or "No
  structure is loaded." beside a volume; `struct.command.nothing-loaded`, EC-6), before its own `when`; the menu greys
  it, a key is refused, a host is told. Declared by the representation, component, contents, measurement, superposition,
  structure, trajectory and clipping commands that change a structure, `camera.orient`, `selection.all`, `set`,
  `around`, `expand`, `invert`, the named selections, `focus.set`/`keep`, `preset.save-current`; not by reads, the
  view's own (`camera.reset`), hover or highlight. Why declared, not inferred from a param's name: a command's need is
  its definition's, and a reviewer reads it there.
- **Priority and aliases** (ui's `priority`, `alias`; commands §4.3): a command says what it is also called and how much
  it matters now. The loads are first while nothing is loaded (`whileNothingLoaded(n)`, `commands/adapter.ts`): Download
  structure, Open files, Download file, Download density, in that order; then 0. Their aliases: "fetch", "load", "open",
  "download" (Download structure; Export no longer takes "download"), "upload" (Open files), "url" (Download file),
  "map", "emdb" (Download density). An extension's stub declares them as its loaded commands do (the listing's fields).
  Show as has a way in per representation type, registered or loaded on first use ("Show as Spacefill", its `presets`),
  found by the type's name and what else it is called ("cpk"): it opens the sentence with the type set; with no
  structure loaded it is greyed with the reason. Why: a person types what they want to see, not the command's name. Why
  declared: what a person looks for first is the command's, not the menu's guess. The commands' context is set again as
  the scene's roots change, so what reads it (a priority, a `when`'s reason, the open menu's rows) follows a load.

### Toggles

- **A command that turns something says its state** (`on`, ui's commands §2.6): Expand, Fullscreen, Show or hide the
  views, XR, Show or hide legends, Spin, Play or pause the story and the audio; each the state it lives in, made once,
  so an open menu's check follows it. A command that sets a node's visibility has none: which node is its argument. Why:
  the menu's row and a program read what the button shows.

### Icons

- **Struct\*'s glyphs are its own** (`commands/icons.ts`, `StructIcons`): the molecular concepts no generic set covers
  (the representation types, the scene's kinds, the measurements, the picking levels) and Mol\*'s mark (`molstar`,
  Home's), drawn to ui's rule for an app's glyphs (styles §4.1) and registered for ui's `Icon` (`@molstar/ui/icons`'
  `registerIcons`, headless) by `registerStructIcons()`: `createStructPlugin` before its commands are made (a command's
  `icon` names them), the viewer at its start, the Struct* stories' preview (a mock draws without a plugin; a test's
  plugin registers them itself). Again is a no-op. Their names type-check by augmenting ui's `AppIconNames`. Why:
  `@molstar/ui` names no app's concept; commands, menus and toolbars carry icon names as data.

### Label words

- **Struct\*'s words in labels are its own** (`commands/label-words.ts`, `StructLabelWords`): the initialisms `pdb`,
  `cif`, `nmr`, `em`, `rmsd`, `sasa`, `dna`, `rna` and the spellings `PDBe`, `3-10` (`threeTenHelix` → "3-10 helix"),
  added to ui's label rule (`addLabelWords`, ui's styles §2) by `addStructLabelWords()` where the glyphs are registered
  (Icons). Again is a no-op; never removed: the plugin's registrations are global for the page, as the glyphs' are. Why:
  `nameToLabel` runs in the forms, the params rows, the command sentences and Struct\*'s own words; ui keeps the web's
  and drawing's words only.

### Effects

A `view` command that declares `replacesData` (showing a snapshot step) rebuilds the data level: it runs in one engine
transaction, is not checked against its effect, and drops the redo list (a redo would restore onto a scene it was not
taken against); it is no step. `commit` (the document; one step), `view`, `transient`, `read`, `output` (beside the lane
or in it, ui's §4.7), `history` (undo, redo: refused while the lane is busy, EC-130). A `view`, `transient`, `read` or
`output` run is checked against what it changed while no lane run started and no undo, snapshot step or restore ran
meanwhile (`config.commands.checkEffects`, on unless a production build): a change of the engine's data tree or of a
checkpoint level's revision is logged as `struct.command.effect` (warning). Why: a misdeclared effect breaks undo and
concurrency silently. An `output` that declares `restores` (a video playing a story or a trajectory) is put back by the
runner: History's checkpoint (the tree, every level) taken before it and restored after it, on every outcome, outside
History (no step; a restore that fails is `struct.command.restore-failed`, a warning); it is not checked. The lane holds
every commit asked for meanwhile, so the restore never undoes another run's commit. Why: a story step sets more than the
tree (the look, the behaviors, the levels); one checkpoint puts all of it back, as an undo does.

### Ids

`<area>.<verb>` or `<area>.<verb>-<noun>`, kebab-case; an extension's areas are its id and those its stub declares
(`stub.areas`: `pae` for Model Archive's `pae.fetch`), never a built-in area; two extensions declaring one area fail
creation (`struct.compose.duplicate-area`), a duplicate command too (`struct.compose.duplicate-command`). A generated
command is `<base>.<kind>.<key>` (Generated, below). Ids are stable: keys, bindings, overrides and links name them.

### Runner

- **Every run** gets a run id (the log's context), its read scope (`options.scope`, else
  `{ origin: options.origin ?? 'person' }`: its own, never the lane's; `runOrigin(options)` is that origin, what every
  reader of who asked reads (a command, a step's origin, a group's scope, a behavior's layer), never the raw option, as
  a run with none is a person's and one given a scope only is its scope's), passes the guards (`runs.guard`: a refusal
  fails the run with its code before anything runs; the security part's link check), then its effect's path. A failure
  that is not an abort is logged at error with its code, command and run.
- **`narrow(scope, work)`** (`runs.narrow` for a feature): the lane run's reads judged in `scope` for `work`, then its
  own again; it narrows only (`file`, `link` < `url` < `person`, `host`, `script`), else `struct.command.scope-widened`.
  Why: an open reads as its file, whoever asked for it.
- **`scope()`** is the scope of the lane run in flight (its origin and what the read policy added), `undefined` between
  runs: the policy-checking asset manager judges every read by it. Why: one lane run at a time, so the lane's scope is
  the scope of every read it causes; a page has no async context.
- **`runs.finish(work)`**: work every lane run (a commit or a group) does after its own, inside its transaction and
  step, before the step is recorded: what a feature keeps derived in the document (style layers' compiled cells). Why: a
  derived write outside a run would have no checkpoint and could land inside the next run.
- **A step's label** is the command's title unless its run names it (`StructCommandReturn.label`: "Preset: <title>").
- **`StructFeatureContext.commands`** is the manager: a lane command composes others in a `group` joined by its run's
  own signal (the manager's `options.signal`).

### Typed

`StructCommandTable` maps every built-in id to its args and result; each area adds its ids where it defines them
(`declare module '…/commands/table.js'`). `run`'s args are required when a command has a required field, its result is
the table's, a dry run's value `StructDryRunTable`'s (else a `SceneDiff`); an extension's id runs untyped.
`plugin.api.<area>.<camelVerb>` is generated from the ids (`createApi`: a helper made once per name, `then` never one)
and runs the same command. **Probes**: `src/_test/api-types.ts`, in the package's `tsconfig` `files`, holds a
`@ts-expect-error` per typed path; `tsc -b` fails when a probe's line compiles. Every lane that adds typed commands adds
its probes.

### Lazy

`lazyCommands(stubs, load, make, alive?)` (`commands/lazy.ts`): `@molstar/ui`'s `lazyRuns` (commands §4.2.1) over
`StructCommand` with the plugin's codes. One definition, the stub, in the feature (id, title, effect, params, `when`,
`check`, `needs`); the chunk gives only the runs by id (`make`), made once at the first run (runs at once share one
load; a failed load is `struct.data.chunk-failed`, tried again next run). An id the chunk lacks is
`struct.data.chunk-failed`; a run cancelled, or its plugin disposed, during the load ends then and changes nothing (the
run's signal; `alive` for an owner that goes without it: `struct.plugin.disposed`). `representation.hide`/`show`,
`scene.pick` and `camera.save-view` are lazy in their minimal features. Why: the minimal bundle carries their
definitions only, and a stub never disagrees with its code. An extension not loaded stubs its commands by the same rule
(Extensions › Lazy); a test over the app's composition finds each before anything loads.

### Conformance

`checkConformance(plugin, { cases, skip, checks })` runs every registered command through `ConformanceChecks`: an
unknown key is `invalid` naming it (EC-246); `describe` and a run agree; a run returns an outcome and never throws; the
effect matches what changed (the document compared by value: the engine's tree as JSON and each level's checkpoint, so a
level's value is plain data); a `view` run may add a step only when its command declares `queues` (the measure tool's
`start` and `pick`): the document must be what its last queued step left and its undone steps must restore it (each undo
accepted); a `commit` that changed something is one step and its undo restores the document; `changed: false` adds no
step (EC-9); a failed commit leaves nothing. A lane's checks join `ConformanceChecks` at its merge; every lane's
commands enter the suite through the default composition.

### Results

A run returns ui's `RunOutcome` (`StructResult`), never thrown; a failure's specific code is `detail.code` (a thrown
coded error's `code`, with its `data`), cataloged in plugin › Codes. A need missing is `blocked`
(`struct.command.needs-missing`).

- **Classes for control flow, codes for programs**: `invalid` (the args, a field's format, `check`: with `field` and
  `allowed`), `blocked` (`when`, a need, the lane for a `history` run), `not-found`, `aborted` (the signal, never logged
  as an error), `failed` (a throw, its checkpoint restored). A refusal's `{ message, code, data? }` from `when` or
  `check` is the outcome's `detail`. Why: a host branches on the class and logs the code, never the words.
- **`changed: false`** is no step and says so (EC-9); a switch takes the wanted state, so the same call twice changes
  nothing the second time.
- **What a run reports beside its result** goes to the log with its run id (plugin › Reporting › Log); a long run is a
  task with its progress (plugin › Reporting › Tasks).

### Menu

The command menu's model, DOM-free; `@molstar/ui`'s `CommandMenu` draws it (`src/commands/menu*.ts`).

- **What the plugin keeps** (`MenuHost`, small): the parts the menu reads (the composed ones, then a lazy one as it
  loads), the formats port's slot, the groups. A format named twice fails creation, or the lazy part's load
  (`struct.compose.duplicate-format`). Before a menu model exists every group is registered as declared and the port is
  empty: a host's `run` relies on each command's `check` (target commands read their targets there).
- **`createStructMenu(plugin, { groupMin?, prefixes?, forms? })`** (`@molstar/struct-plugin/commands/menu`, apart from
  the main entry, so a host that draws no menu carries none of it). The first one installs the formats port
  (`menuFormats`: `target` built in, read by the target reader: live words (`selection` with what is selected now,
  EC-13), named selections, the composed keywords by fuzzy match, two addresses to fill on an empty field; a text the
  reader refuses, a broken query with its position, is `invalid` on its field for `run` and the sentence alike; a
  query's language is its second control, shown only while the text reads as a query (EC-5), its value the qualified
  text; a keyword, address or query that selects nothing is `notFound` (`not-found` for a host, a warning in the
  sentence) naming where it looked; a query's completion is explained (its language, what it selects, where); a target
  in two structures or more lists one row per structure, `@<ref>: <target>`, named as the scene's rows name them
  ("1CBS", "1CBS (2)"); then each part's `menu.formats`) and the shown groups (`MenuGroups`, a lazy contribution after
  every part's own: a group only while it holds `groupMin` listed commands at any depth, 3, the viewer's
  `menu.groupMin`, 0 all; made again on the next read after the commands change; a smaller group's commands browse as
  ungrouped ones; a group with a shared argument always stays). Each menu holds its `groupMin` until `dispose`, the
  latest still held applying. Its prefixes: the parts' `menu.prefixes(ctx)` then the host's, a char once (a later one
  `struct.menu.prefix-taken`, a throw `struct.menu.prefix-failed`, each left out), read again when a lazy part loads; a
  command's own form by id, opaque (the viewer's view), found only while its command is registered.

- **A browsed row's preview**: the manager's preview port takes a command's `preview` value `{ show(): () => void }`,
  shows it while the row rests (after ui's browse delay) and calls what `show` returned when the highlight moves, the
  menu closes or a run starts. Why: the overlay is the command's (a preset's, plugin › Presets › Menu); the plugin only
  times it.

### Generated

Commands made from what is loaded (F-CMD-11; `src/commands/menu-generated.ts`), through `@molstar/ui`'s lazy commands.

- **Prefixes are declared statically** (`StructFeature.generated`, a lazy stub's `generated`): `{ prefix, key? }`,
  `<base>.<kind>` and the shape of a key. An id under one with a key of that shape is accepted before anything is made,
  before `init`, before a lazy part loads (EC-10): a key or a binding naming it is not reported missing (`hasCommand`),
  an override `<owner>.command.<id>` passes creation when its owner declared the prefix, applied when the command is
  made (`null` leaves it out). A typo of the base, or a key of another shape, is reported (EC-390); a well-shaped key
  the data lacks (`selection.set.chain.Z`) cannot be known before `make` and is accepted.
- **Ownership**: an override of an id another part registers fails creation (`struct.compose.unknown-override`); a
  prefix over another part's registered command fails it too (`struct.compose.duplicate-command`, both owners); a
  source's id outside its owner's prefixes is left out.
- **Sources** (`ctx.generated.register({ make, groups? })`, `stale()` when what it reads changed; `dispose` takes its
  groups away): `make` runs on the next read that needs them (`query`, `children`, a `get` of an id they may hold, a
  run), never per change, and returns `undefined` when nothing it lists changed. Their groups join the parts'.
- **The selection's**: `selection.set.chain.<auth id>` and `selection.set.entity.<id>` for the current structures, in
  Select › By chain, By entity; each runs `selection.set` with an expression of its chain or entity (an id a text would
  misread, `AA` or `1`, selects what it names), `view` and `safe` as `selection.set`, its `count` on its highlighted row
  ("12 residues · 96 atoms", EC-13); made again when the ids or the entities' descriptions change. They enter the
  conformance suite as any command. The Select group carries the mode as its shared argument (`op`: Replace, Add,
  Subtract, Intersect; `@molstar/ui` commands §2.3): `selection.set` sits in it, and a generated command passes the mode
  it is given to `selection.set`.
- **The selection's queries** (`src/commands/menu-queries.ts`; v5's `StructureSelectionQueries`, its amino acids,
  nucleotides and elements): made with something loaded, in Select's groups, each `selection.set` with the shared mode.
  `selection.set.keyword.<key>`: the keyword registry's by kind: Type (polymer, protein, nucleic, ligand, ligand with
  connected, water, ion, lipid, branched, coarse, non-standard, hydrogens; a built-in keyword no group lists joins it,
  `all` is `selection.all`'s), Structure (helix, sheet, backbone, side chains, with the trace, trace), Rings and bridges
  (rings, aromatic rings, disulfide and NOS bridges), Manipulate (surroundings, surrounding ligands and atoms,
  complement, covalently bonded, covalently or metallic bonded, bonded component, whole residues: v5's that the registry
  has; they read the selection's atoms: greyed "Select something first: it reads the selection" with nothing selected,
  "Select atoms first (the selection is 4 volume cells)" with other kinds only), and a part's keywords under its title
  (`select.part.<id>`: a composed feature's `targets.keywords`, a lazy stub's `keywords`; any other, one registered
  later, under More). The key is the keyword's name, or one made from it (lower case, any other character `-`:
  `Proline_Only` → `proline-only`), never dropped; a keyword whose key another has is left out and said once
  (`struct.selection.query-key-taken`). The set is made again when the registry's keywords change (its key holds them),
  on the next read after a change of the scene. `selection.set.residue.<code>`: v5's amino acids and nucleotides (RNA's
  and DNA's together, "Select adenosine (A, DA)"), matching author component ids as v5's, each greyed "None in the
  loaded structures" where no current structure holds one by the same ids (each model's read once).
  `selection.set.element.<symbol>`: the elements the current structures hold (`uniqueElementSymbols`), by name ("Select
  sulfur (S)"). A title is "Select" and the keyword's description. What a query selects is said on its highlighted row
  (its count, as By chain's), never resolved to list it: listing costs nothing per structure size.
- **The look's groups** (the `look-menu` feature's, plugin › Presets › Menu): Preset (its rows
  `structure.apply-preset.<id>`, `structure.apply-preset`, `preset.save-current`, `preset.remove-saved`; the mode its
  shared argument) and Styles (`representation.color-by`, `.color`, `.set-palette`, `.add-layer`, `.wiggle`, the quick
  styles' rows `structure.apply-style.<id>`), the families Scene's toolbar opens the menu at.

### Links

- A link and a snapshot's on-load commands run as origin `link`; only commands flagged `safe` run, and
  `config.security.linkCommands` (default `'safe'`; a list of ids or `area.*`) only narrows them. A refused link is
  `struct.security.link-refused`, its reason naming the command ("runs `data.load-url`: not allowed from a
  description").
- The flag's rule, in the conformance suite (`checkSafeFlag`): a safe command's effect is `view`, `read` or `transient`;
  a `commit` one is safe only when it changes nothing but visibility; `settings.*` and `storage.*` never are, and a link
  refuses them even when flagged (they change what the person keeps). Why: the flag sits where the effect is known.

## History

- **A `commit` run is one step** (`@molstar/ui`'s `HistoryModel.run`, labelled by the command's title or the run's
  `label`, its `target` the run's or its text `target` argument: History's row says what it changed) taken in one engine
  transaction (`state.data.transaction`, its own revert on a throw) with a checkpoint; a run that throws or aborts
  restores it (F-HIST-1); `changed: false` is no step (EC-9). A run inside a lane run or a group is part of its step
  (`within`), never a step of its own.
- **Gestures coalesce** (EC-134): runs with the same `gesture` and the definition's `coalesce` key are one step, its
  checkpoint taken at the first (an open history group keyed by both); ui's `endGesture` closes it (the runner's
  `endGesture`, a transaction's commit), told `committed` once then; another run closes it too. A discarded gesture (a
  cancelled drag, its runs put back) is no step and tells nothing; what of the view its runs took by making a structure
  again (the selection, the focus: view state, in no checkpoint) is held by reference before the first run of a
  `reshapesScene` command and given back (`CheckpointLevel.hold`), unless somebody changed it meanwhile. A command a
  transaction sends coalesces.
- **Undo is a command**: `history.undo`, `history.redo`, `history.go { step }` (the position after `step`; `0`, before
  every step: History's Start), effect `history`. Refusals are `blocked` from `when` with their code:
  `struct.history.nothing-to-undo`, `…nothing-to-redo`, `…too-old` (past the kept checkpoints, EC-131), `…unsafe` (a
  change outside commands, `history.invalidate`, EC-133); a move to the latest step `struct.history.latest`, to an
  unknown one `struct.history.not-in-history` (`history.go`'s `check`: `invalid`); `history.go`'s `when` refuses while a
  change runs (`…unsafe`) or with nothing to move (`blocked`), never a failure.
- **Bounds**: `config.history.limit` steps keep their checkpoint (the history's `checkpoints`); past
  `config.history.maxCheckpointBytes` over every kept checkpoint (each estimated as the latest's size), the window
  shrinks, the oldest "Too old to undo", said once (`struct.history.checkpoints-dropped`, EC-132), and grows back when
  it fits; no per-step budget turns undo off. A restore slower than `config.history.applyBudgetMs` is said
  (`struct.history.slow-step`) by the label of the step undone or redone, a failed run's by its title.

### Step labels

A step says what was done to what: a command naming a target and a theme or a style returns its run's `label` from the
one words module (`commands/step-words.ts`: `StepWords`, `targetWords`, `nodeWords`, `colorWords`, `inSentence`; loaded
with the first step that needs it, off the app's start), and `target: ''` (the target is in the label, not repeated
beside it): `representation.color-by` "Color all by secondary structure", `representation.set` "Show polymer as ball &
stick", `representation.color` "Color ligand red", `representation.add-layer` "Add transparency layer to water" (no
article before a kind: it reads for every kind), a cleared value (`'clear'`) "Clear transparency on water", "Clear color
on ligand", a targeted `structure.apply-preset` "Apply polymer cartoon to 1CBS" (untargeted or over `all`: "Preset:
<title>"). A target reads by its `label` when it has one (what the person called it: a script's selection as written,
"resn REA"), else as typed; a node it names (`@ref`, `@ref: chain A`, `{ node }`) by its label, else its kind ("a
component"), never its ref ("chain A of 1CBS"); a compiled query "the query", a combination "the combined selection",
exact atoms "the picked atoms". A color by its name when it has one ("red", from `#ff0000` too), else as hex. A title
inside a sentence takes the forms' casing (ui's `nameToLabel`: "chain ID"), lower case but for initialisms and words
written their own way (`pLDDT`). Why: "Color by" with "all" beside it read as "Color by all", and a ref is no word
(reporting › Language: one module per area).

### Groups

The manager's `groupHooks` are the runner's: `begin` takes one checkpoint and one engine transaction (a history group),
`commit` makes it one step labelled by the group, `rollback` restores it; a group with no inner change is no step.
Joined groups (a lane command composing others) are part of their run's step.

### Checkpoint

The engine's data tree, held as its immutable value (persistent: it shares structure with the later trees, so holding it
costs only what changed since; restoring it is one engine update that rebuilds only the cells that differ, as the
engine's transaction does), and each checkpoint level's saved state (`CheckpointLevel`: `id`, `revision`, `checkpoint`,
`restore`, and `hold` for the view state a cancelled gesture gives back; a feature adds one through
`ctx.checkpoint.add`). Its size estimate is the tree's cells × 90 bytes (the engine's snapshot of 10,000 cells retained
0.86 MB). Why not the engine's JSON snapshot: it costs time and heap per step for what the persistent tree already
holds.

## Keys

The `keys` feature (`src/features/keys/`, in the default spec) brings `core.behavior.keys`, which runs what a key gives,
and `plugin.models.keys`, which lists it. Keys are the plugin's and DOM-free: the viewer forwards a focused viewer's
keydowns (`input.keyInput(chord, modifiers, scope)`, the canvas's through the bridge as `canvas`); only the focused
viewer reacts (EC-240).

- **One keymap, the plugin's**: `@molstar/ui`'s keymap gets it as its app layer (a default's or the table's keys, every
  one: several keys per command; `null` where the table took them away), so `manager.shortcut(id)`, Help and the menu's
  caps show it; the manager's `handleKey(event)` reads a keydown as the plugin's key input (ui's rules: repeats, IME and
  handled events ignored, a text field keeps all but ⌘/Ctrl chords, a part that steps its arrows, Home, End, Page, Space
  and Enter, an open menu every plain key, a control a press activates (a button, a link, a check) its Space and Enter,
  the scope the nearest `data-msui-scope`), so a viewer calling it runs a key once, through the behavior. Why the
  plugin's: keys are a behavior with layers, kept preferences and EC-390, the same headless.
- **Without the feature** (the minimal spec: no canvas, no Help) the commands' own keys, undo's mod+Z and redo's
  shift+mod+Z, run through ui's `handleKey` as they are; `input.keyInput` takes none.
- **Three layers, last wins**: the defaults (a command's own `shortcut`, else `DefaultKeys` for a command that carries
  none: `?`, mod+S, mod+O, Escape (`focus.escape`) global; B and alt+←, mod+A, F, R on the canvas; the story's ← →,
  Space, `,` `.` are the snapshots commands' own), then the behavior's `table` (command id → a key, a list, or `null`
  for none), itself layered as every behavior's params (plugin › Behaviors › Layers): the composition's
  (`overrides['core.behavior.keys']`), a host's `update` (held for the run), a person's remap (origin `person`, kept in
  `settings` under `behaviors.core.behavior.keys`), merged by entry. Why one table: a host changes one key without
  restating the rest, and Help's "Change keys" is one `update` (`remapUpdate({ command: keys | null | undefined })` in
  `features/keys/remap.ts`, a module of its own for a view's chunk: `undefined` is Reset). `personKeys(models.settings)`
  (the same module) is the person's entries as kept, what Help resets.
- **A table entry** is a key, a list of keys or `null` (none); another shape is refused in every layer (an override
  fails creation, an update is `invalid`, a kept layer is dropped with `struct.settings.dropped`) through the behavior's
  `check`, and never breaks the keymap.
- **Chords** are written once with `mod` (⌘ on macOS, Ctrl elsewhere) and compared by `@molstar/ui`'s chord id (`keyId`:
  `shift+mod+P` is `mod+shift+p`, `alt+←` is `alt+arrowleft`, a symbol's Shift its own); one that reads as no key is
  skipped, said once a set (`struct.keys.invalid`).
- **Scopes**: a command's `scope` (else its default's, else `global`); a key in a scope goes to that scope's commands,
  then the global ones; the first that can run (`describe`) takes it, so a scoped one that cannot run never swallows the
  global one (EC-20). None can: a key that never types (⌘/Ctrl without Alt) runs the nearest, refused with its reason
  (the behavior's `last`); a plain key goes on as a `key` event, its refusal said when the focus is in the viewer (ui's
  commands §6.1, `tell`; `models.keys.refusedFor`).
- **Shadows** (`keymap.shadows`): a key a scoped command has and a global one too; inside the scope the scoped one runs
  first, the global one elsewhere: not a conflict, but Help says it.
- **Conflicts** (`keymap.conflicts`): commands on one key in one scope; the one that runs is the table's over a
  command's own over a default, then the registration order. Between behaviors, a nearer scope's key behavior takes a
  key first and the shadowed one is said (`struct.behavior.shadowed`, B-5).
- **EC-390**: a default key to a command the composition lacks is skipped silently (the minimal spec has no selection);
  a host's or a person's is said once a set (`struct.keys.missing-command`). A generated id is a command before it is
  made (EC-10): its key binds and runs it once made.
- **The engine's canvas bindings** (rotate, zoom, clip, picking) are the engine's, never a key's (F-CANVAS-8).

## Targets

`Target` (`src/selection/types.ts`): plain JSON, what a command takes, a component holds, a session stores; an optional
`label`, what the person called it (a script's selection as written), is the words a step says and never resolves
anything (plugin › History › Step labels). Its `select` is an address form: `all`, `selection` (the live selection, read
at run time), `keyword`, `address`, `query` (with its `language`), `expression` (compiled MolScript), `bundle` (exact
atoms, with a `structureHash`), `node`, `combine` (union, intersect, subtract), `around` (a radius, whole residues by
default), `live` (`selection`, `focus`).

- **The target reader** (`plugin.targets`, `src/selection/reader.ts`) is the core's: every composition has it. Text is
  read in order: `selection`, `focus`, `all`; `@<node>`; a keyword (any case and number, `Ligands`) or an address; a
  named selection's name; `(`… MolScript; else a query in the default language. Two qualified forms come first:
  `<language>: <query>` (a composed language, `vmd: resname REA`) and `@<structure>: <target>` (the target in that
  structure only, `structures: [ref]`); `print` writes both, so what it prints reads back (the menu's language control,
  a completion row per structure). Why that order: words people type first, a query last, so a keyword never needs
  quoting. A name that also reads as a keyword or an address is `struct.target.ambiguous` with both readings
  (`data.readings`), never silently shadowed.
- **An address is never a query's word**: a chain before a space or an atom is capitals and digits (`B 50`, `A.CA`), a
  chain alone one capital (`A`); the query languages' words (`resi`, `resid`, `id`, `index`, `b`, `q`, `name`, …) and
  names like `HOH`, `REA`, `CA`, `1CBS` read as queries.
- **Parse once**: a query is compiled when read, never run; a broken one is `struct.target.invalid-query` with its
  offset (EC-5). A command's `check` reads and resolves its target (`targetRefusal`), so a broken query or an ambiguous
  target is `invalid` on its field before the run. Compiled queries are kept by (language, text), but for text naming a
  named selection.
- **The normal form** (`normalize`): keywords, addresses and queries compiled to an expression; unions and intersections
  flattened and sorted; live forms, nodes and bundles kept. `key` is its JSON: equal targets resolve once. `print` gives
  the text back where one exists (a query only in the default language).
- **Live parts are read when stored** (`snapshot`, EC-279): a component, a named selection, a focus hold what the
  selection or focus selects then, never a live reference; an empty selection read so is `struct.selection.empty`. A
  node, anywhere in the target (inside a `combine` too), is its own target in its structure: unless the target names its
  structures, the stored one keeps those its live parts were read in (a node's, the selection's or focus's own). Why: a
  component's selection read alone would reach every current structure.
- Components compile what the engine reads itself (static keywords, MolScript) to its own types and the rest through the
  reader (`compile`): addresses, other languages, extensions' keywords, `around`.
- `Loci` never appears on the main entry's types; the plugin's features use the engine's atoms internally.

### Resolution

- **Per structure**: in the structures a target names, a node's own, else the current ones (plugin › Scene › Current
  structures). Each compiled form's atoms are cached by (key, structure version), least recently used past
  `config.targets.cache.size` (256): a repeated target (a layer, a hover label) costs a lookup. Live forms, nodes,
  bundles and combinations holding them resolve each time.
- **Numbering**: addresses read author numbering (`config.targets.numbering`: chain, number and insertion code as papers
  print them); `label:` or `numbering: 'label'` reads label numbering. A number two residues share selects both unless
  the code is given (EC-270). Forms: `A`, `A:12-40`, `A:12-40.CA`, `A:12A`, `2` (an entity), a list, read permissively
  (`A/120`, `A 120-130`, a trailing comma); a chain alone reads as an address only in capitals, so a lowercase word
  stays a query.
- **Keywords** are a registry: the built-in set (`all`, `polymer`, `protein`, `nucleic`, `ligand`, `water`, `ion`,
  `lipid`, `branched`, `coarse`, `non-standard`, `backbone`, `sidechain`, `hydrogens`, and the rest of v5's
  `StructureSelectionQueries`: `trace`, `sidechain-with-trace`, `helix`, `sheet`, `ring`, `aromatic-ring`,
  `disulfide-bridge`, `nos-bridge`, `ligand-with-connected`, `surroundings`, `surrounding-ligands`, `surrounding-atoms`,
  `complement`, `covalently-bonded`, `covalently-or-metallic-bonded`, `bonded-component`, `whole-residues`; each v5's
  own query, so its atoms are v5's: `selection/_test/keywords-v5.test.ts`; v5's `current` is the `selection` form, its
  hidden internal queries no keyword) and `StructFeature.targets.keywords`. Words apart read as one (`aromatic rings`).
  One no composed feature has is `struct.target.unknown-keyword`.
- **A keyword of the selection** (`TargetKeyword.ofSelection`: v5's `referencesCurrent`, its expression reading
  `current`) is a live form: resolved, each structure's selection is its current, as v5's `getSelection` gives the
  selection manager's (none: empty); stored (`snapshot`), for one structure (the target's, else the selection's only
  one): its expression with that structure's selection read then in place of `current` (an empty selection
  `struct.selection.empty`; a selection in several structures and none named `struct.target.ambiguous`). Several
  structures are stored one target each (`snapshotPer`): a component each (`component.add`), a layer's query each
  (`asQuery`'s `per`). Never compiled alone, never cached. Why: a component of the surroundings keeps what they were
  when made, as a selection stored does (EC-279), and a structure's query never holds another's atoms.
- **What a keyword reads is attached first on a command's path** (`TargetKeyword.ensure`, v5's `ensureCustomProperties`:
  `helix` and `sheet` the engine's computed secondary structure): `targets.prepare(target)`, awaited by `selection.set`
  (and `add`, `remove`, `intersect`), `focus.set`, and every component made (`ensureComponents`: `component.add`,
  `representation.set`, the focus's component), for the structures in scope. Resolution stays synchronous and reads what
  is attached: a command's `check` (`targetRefusal`), hover, the look's layers and themes, the measurements, `resolve` /
  `resolveLoci` from code and the API's reads see nothing for `helix` or `sheet` on a structure nothing attached it to
  (no cartoon, no sequence band, no command above run on it). A resolution of such a keyword is never cached (attaching
  does not move the structure's version). Why: a command's `check` resolves synchronously; attaching is an async
  computation (DSSP).
- **Languages** are composed (`StructFeature.targets.languages`): MolScript is built in; `QueryLanguages` brings PyMOL,
  VMD and Jmol from `@molstar/struct-query-language`'s transpilers, a chunk of their own its `init` loads (at creation,
  not at the first query: reading a target is synchronous, a command's `check` reads it), so a minimal plugin carries
  none and MolScript (`src/selection/molscript.ts`) imports no transpiler. The default language
  (`config.targets.defaultLanguage`, `pymol`) falls back to MolScript where it is not composed. PyMOL text may name a
  named selection.
- **Ambiguity**: a target meant for one structure (a focus, a measurement's point) that selects atoms in several is
  `struct.target.ambiguous` on its field, `data.structures` and `data.allowed` naming them (`config.targets.ambiguous`:
  `ask`; `all` takes the first). A target that names its structures is never ambiguous.
- Nothing selected is `struct.target.not-found` where a command needs atoms (a selection operation, a focus, a camera
  move), with what was searched.
