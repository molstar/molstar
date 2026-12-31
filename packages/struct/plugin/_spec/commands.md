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
| `painted` | none: no run waits; the page's (`domPorts`, ui's `pagePainted`) resolves once what shows is painted, and a run a person starts waits for it. Why: the press is answered before its work holds the page                   |

- **The clock drives the engine's loop** (`EngineLoop`): a frame asked for runs the loop's `tick` at the clock's frame
  time, synchronously, and asks again while the canvas has work or a state animation runs. The engine's own loop (the
  global animation frames) is never started. Why: tests and exports step frames deterministically. A tick may leave its
  frame out (`mayWait`): with illumination while the GPU is behind (graphics › `canvas.md §1`), the canvas not idle; not
  on a manual clock, whose frames are the same on every run.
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
  begins an edit through the model (`models.density.edit`, `models.scene.edit`, `models.scene.editParam`; `editSpec` and
  `paramSpec` the same edit for a control that begins its own), which makes the key, the send and whether it is live
  (from its command: one that re-makes is not).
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
- **The color theme is one value, whole**: a row inside it (`colorTheme:uniform/value`) is a part of the edit of
  `cell:<ref>/colorTheme` (`partOf`, `editParam`, `paramField`). Why: a color is changed in a form's row, by a swatch
  and by a page's control (Values); by keys of their own the one would not show what the other asks. Two presses on it,
  the second while the first is on its way, are one step (ui commands §4.8).

- **Dropped where the scene is another** (`isSceneEdit`; ui commands §4.8, `drop`): a story's step shown and a session
  opened end every open or released edit of a thing of the scene (`cell:`, `cut:`, `density:`, `frames:`, `layer:`,
  `measurement:`, `particles:`, `pose:`), a panel's row, an eye and a page's value alike: nothing more is sent, nothing
  put back, no step, the rest of the press is no edit. A step's drops before the scene changes too, as a send runs
  beside it. An edit of the app's (`setting:`, `look:`, `behavior:`) goes on. Why: the next step has the same refs, so a
  drag wrote its value, or the one before it, into a picture nobody touched.

### Values

`plugin.value(name, word, options?)` (`src/values/`): one value of the scene for one control, the page's own or ui's:
`plugin.value('density', 'isovalue')`, `plugin.value('ligand', 'color')`. States `value`, `limits` (`min`, `max`,
`step`), `choices`, `status`, `message`, `of` (what has it, as the Scene panel says it); `kind`, `label` and `unit` for
who draws it; `set` (one step), `onChange` while a control moves, `commit` and `cancel`; `dispose`. Its methods can be
taken off it and spread, as a field's (ui field §3).

- **The same edit as the panel's row**: its key is the row's (Overlay), so a drag of either shows in the other at once,
  makes one step, and is refused in both. Its runs are a person's (`personRuns`): their step to undo, a refusal told.
- **Words are an open list** (`StructValues`, typed; `StructFeature.values`), below. Two features may say one word, each
  of its own nodes. Never a param by its path: that would make the engine's params API. A lazy part's words are not
  read.
- **Read again at each change of the scene**: an update, an undo and a session bring back what it follows; one that
  comes in the middle of an edit is read as that ends. The names are listed once a change, for every value. Not there
  yet, gone, of another kind, or several: `absent`, and `message` says which there are; a `set` then says the same and
  does nothing, and is not kept for later. Where another of the name comes later, the one followed stays, and `message`
  says so. Why: opening a second map must not take the first one's slider away.
- **What it has followed is remembered** (the last eight, by ref): the first of them that is there wins, so an undo of a
  removal brings the value back to it. Gone, with another of the name there before: that one, and `message` says it
  moved (`#1/Ligand`). One made again in its place (an update's) is no move. A session opened forgets them.
- **Gone in the middle of a drag, taken back by Undo, a story's step shown, or another session opened**: nothing more is
  written, and the rest of the press is no edit of what comes next: its `commit` says `struct.value.cancelled`. Taken
  over by another control of the same value, it goes on when it moves again.
- **What it cannot be** is said in `message` and `failed` as it is asked, and by `commit` or `set`
  (`struct.value.refused`), until something else is asked.
- **Let go of**: `commit` (an element's `change`), or three seconds of rest, but for a control that begins its press
  (`gesture.begin`, ui's own). Why: an open edit holds up a save, and a range input taken away and back to where it was
  fires `input` and no `change`. A page's drag that rests that long and goes on has two steps: one that says
  `gesture.begin` at the press and `commit` at `pointerup` has one.
- **Disposed**, itself or with its plugin: `absent`, and `message` says so.
- **`limits`** are 0 to 1 until it is there, never undefined: a page that reads them at once gets no error.
- **Whose it is after an update of a document**: a person's, until the document says that branch differently (Loading ›
  MolViewSpec; the runtime's `load.md §7`, Params). A page that keeps the number itself takes it from `value`.
- **Written wrong** (a word there is not, the name and the word swapped, an unknown option) throws
  `struct.value.unknown` with the line to write.

#### Names

The first of these that finds any: a node's ref; the name a document gave it (its MolViewSpec `ref`, on what is no row
too: then the rows below it), or a tag; its label, any case, or a structure's number (`#2`, and `#2` of `#2.1`); labels
from the outside in (`1CBS/Ligand`); a word's own names for the only one there is (`density`, `map`). It means what has
the value there or below. Two of one label are `Ligand (1)` and `Ligand (2)`, the bare label both. A name a message
gives is one that is read back, a structure among its like by its number (`#2/Ligand`): `1CBS (2)` is another's as the
first one goes. A value that follows by such a count stays with what it follows. A name of what has another word's value
and not this one's: `message` lists the words it has.

#### Words

| Word       | Of                                            | Reads                                            |
| ---------- | --------------------------------------------- | ------------------------------------------------ |
| `isovalue` | a map's surface, a streamed channel           | σ, or `{ unit: 'absolute' }` the map's own units |
| `color`    | a picture, a component's together, a channel  | `#rrggbb`                                        |
| `opacity`  | the same                                      | 0 to 1                                           |
| `visible`  | any row with an eye                           | its own eye, what is under it keeping its own    |
| `colorBy`  | a structure's picture, a component's together | a color theme's name                             |
| `style`    | a structure's picture, each its own           | a representation type's name                     |

- **`isovalue`** is in the unit asked, whichever it is stored in: a slider's ends must not change because the panel's
  unit did. Taken to the map's range (the engine refuses none), σ by 0.01. A streamed channel's is sent at the release,
  as its row's is.
- **`color`** is undefined under a theme with no one color, and `message` names the theme. A set takes a CSS name,
  `#rgb` or a number and makes the theme uniform; by element it is the carbons' and the other atoms keep theirs. Layers
  and a selection's colors stay over it. `colorBy` has the same key.
- **A component's pictures together** (`joined`): undefined while they differ, so any value is a change. All are set in
  one step; a cancel, or one that is refused, puts back each its own.

### Audio

`models.audio` (`src`, `state`: `idle`, `loading`, `playing`, `paused`, `failed`; `time`, `duration` in seconds) and
`audio.play { src }`, `open { src }`, `toggle { src? }`, `pause`, `stop`, `seek { time }`, `close`: the `audio` feature
(default spec only), transient and `safe` (the descriptions' audio links run them, plugin › Markdown). Never in a
session or a checkpoint.

- **One player per plugin**: another `src` closes the one open first; a report from a closed player changes nothing.
  Why: a narration is one voice.
- **The media port plays bytes** (`options.media`: `open(source) → { play, pause, seek?, onState, dispose }`, source
  `{ name, bytes, type? }`). The plugin reads them: `src` found like a picture (a file of the story's `.mvsx`, else what
  the engine's URI resolvers answer), else read through the policy as origin `file` (the security part's manager,
  `forScope`), both within `config.markdown.maxAudioBytes` (32 MB, the core config's `markdown` area: the descriptions'
  items; `struct.security.bound-exceeded`). Why: the policy and its bounds judge audio as any file's read; the port
  imports the DOM, the plugin never does. The engine's audio element is not used.
- The same `src` in another story is another file (compared by address), so it is read, not resumed.
- **A resolver's output is trusted**, not judged by the policy: resolvers are the composition's (an extension's), never
  a file's; a malformed data URI fails `struct.audio.failed`.
- **No port, no audio**: every `audio.*` is blocked, `struct.audio.unsupported` (headless, EC-366). A refused or failing
  read fails the run with its code (the policy's issue reported) and leaves `failed`; a player that will not play fails
  `struct.audio.failed`, and an error the player reports later sets `failed`. A browser's autoplay rule
  (`NotAllowedError`) is no failure: the narration is open and `paused`, and the run says that a press plays it. Why:
  the first press on a play button plays; "Could not play" would be false.
- **The states**: `play` reads (`loading`), then starts the port's player (`loading` until its `play()` resolves), then
  plays; the same `src` resumes the same way, or is `Already playing`. `open` reads and stands ready, `paused` from the
  start (a story's first step); a `play` or `toggle` while it reads plays it. What was asked while it starts wins: a
  pause leaves it `paused`, a stop `idle` at the start, a close or another source drops it. `pause` while loading opens
  it paused; `stop` pauses and seeks to the start (`idle`, `src` kept), while loading drops the read; the end reached is
  `idle` at the start; `seek` moves within the length, playing or not (an idle one is then `paused` there). `close`
  disposes the player and clears `src`. `toggle` with another `src` plays it, else pauses what plays or loads and plays
  what is open; with nothing open it fails `struct.audio.no-source`.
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
  loaded is `not-found`, naming the loaded ones, `#1 1CBS` (a ref removed since its choice: by the name it was shown
  by). A command that needs one starts at the one loaded, when one is, in the menu and in a host's run alike (the
  adapter's `defaults`, ui's commands §2.5); where it may be left out, the command's own rule says which. A host's or an
  agent's run gets the name resolved to its ref, before any menu exists too (`commands/structure-format.ts`, the formats
  port's base). Why: a ref is never what a person types.
- **`reference`, `ref`, `node`, `volume` and the lists `structures`, `targets`, `atoms`** are read alike (`Conventions`,
  `readStructures`): `reference` as a `structure`; a node by its ref, a structure by its name, any by a label that only
  it has (a map before its isosurface); a text that names nothing goes on as it is, for the command to refuse.
- **A command that acts on a loaded structure says so**: `needs: ['loaded-structure']` (`LoadedStructure`), a need read
  at run time, never a composition one: while no structure is loaded it is `blocked`, "Nothing is loaded." (or "No
  structure is loaded." beside a volume; `struct.command.nothing-loaded`, EC-6), before its own `when`; the menu greys
  it, a key is refused, a host is told. Declared by the representation, component, contents, measurement, superposition,
  structure, trajectory and clipping commands that change a structure, `camera.orient`, `selection.all`, `set`,
  `around`, `expand`, `invert`, the named selections, `focus.set`/`keep`, `preset.save-current`; not by reads, the
  view's own (`camera.reset`), hover or highlight. Why declared, not inferred from a param's name: a command's need is
  its definition's, and a reviewer reads it there.
- **Priority and aliases** (ui's `priority`, `alias`; commands §4.3): a command says what it is also called and how much
  it matters now. The loads are first while nothing is loaded (`whileNothingLoaded(n)`, `commands/adapter.ts`): Load
  structure, Open files, Load file, Load density, in that order; then 0. Their aliases: "fetch", "load", "open",
  "download" (Load structure; Export no longer takes "download"), "upload" (Open files), "url" (Load file), "map",
  "emdb" (Load density). An extension's stub declares them as its loaded commands do (the listing's fields). Show as has
  a way in per representation type, registered or loaded on first use ("Show as Spacefill", its `presets`), found by the
  type's name and what else it is called ("cpk"): it opens the sentence with the type set; with no structure loaded it
  is greyed with the reason. Why: a person types what they want to see, not the command's name. Why declared: what a
  person looks for first is the command's, not the menu's guess. The commands' context is set again as the scene's roots
  change, so what reads it (a priority, a `when`'s reason, the open menu's rows) follows a load.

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
- **No target is no default**: a run of the page's or of a group with a target's key given as `undefined` (`target`, a
  measurement's `a` to `d`) is refused, `struct.target.undefined`; left out, the key keeps the command's meaning. Why:
  `{ target: e.at }` of a click on nothing cut everything (`clipping.add`), or used the selection.
- **An inner run** (a group's `run` and `group`, a run or a group given its maker's `signal`, either one, or the
  group's; a behavior's through its `ctx`) never has more than the narrower of what it asks for and what it stands in:
  `file`, `link` < `url` < the others; of the hosts a person allowed, only those both have. An origin given without a
  scope is its scope too; given both, the scope is what every reader goes by (the guards, `readAs`, the reads, the
  step's and the log's words) and the origin follows it, but a link's stays a link's. Asking for nothing, it is what it
  stands in (a host's load applies its preset as the host). A link's stays a link's, whatever it asks for. One place
  says it (`runner.stands`, `innerScope`), for every way to make one; the guard then refuses an unsafe command of a
  link's by its name, in a group or not: a safe command composes safe ones only. What comes after (the guards, the
  command, its `before`, its dry run, its assets) reads the settled options only, never what was asked
  (`Standings.settled`). In a lane whose reads are narrowed (an open's `runs.narrow`) its inner runs are as narrow. Why:
  a command's author cannot widen who asked by how they compose.
- **What a target leaves out** is told by the runner, once the run is done, never by a command: of the arguments the run
  read as targets (`targets.hear`), whatever their names, a list's too, the parts of an address list that select nothing
  where others do. A person's run says it in its answer, beside what it did ("6 atoms selected; B:248 and B:273 select
  nothing"; the title where the command has no message), with `leftOut` on its result, which makes the status line's one
  message a warning; any other origin's, a group's or an inner run's goes to the Log (`struct.target.part-nothing`), not
  where the outer run was given the same; a quiet run's to its caller alone. Why here: a color, a frame or a measurement
  on part of what was asked reads as success, and a new command would forget it.
- **What cannot be known**: a run given a signal made from another (`AbortSignal.any`), or none, stands in nothing and
  is the page's own code. A command that makes runs hands them its signal; ours do, the extensions' too, or say they are
  the plugin's own (`PluginsOwn`, a video's playback: the host's, as its stop runs once the export is cancelled), held
  by a test over the sources (`src/_test/runs-made.test.ts`).
- **A lane run inside one** is refused with words whichever of its two signals it is given (ui knows only its own:
  `outer`). Why: with the other it waited for its maker, for ever.
- **Who is told** is apart from who may do what. A run with no origin has a person's rights and is the page's own code:
  it answers its caller only. A **press** is marked where the UI runs commands: a run given `origin: 'person'` by name
  (a view's `run`, the menus, keys and the band), a behavior's on a person's gesture or key (the canvas's bindings), a
  handle's release and a link pressed (`pressed: true`; a link's rights stay a link's). The run's `command` occurrence
  and its task say it: `by: 'press'`, `'behavior'` (the plugin's own doing: a behavior's run, a snapshot's on-load
  link), or none; `within` is the run it is part of, whose end is the answer. **A group a press made** is told once, by
  its title (ui's `commands.outcomes`, `group`): its runs have its title (`group`) and are passed over; a group of a
  page's or a behavior's is not told, its runs as they would be alone. A behavior's run after an await is a press only
  where it was given nothing but gestures and keys since it is on: whose late run it is, nothing says, and one in doubt
  is none (it is told when it fails, as any of the plugin's own). A page that hands on a press of its own marks it. Why:
  a page's `history.undo()` was told as the person's. **Made in passing** (`passing`, on the run's options and its
  occurrence): a click on nothing. Where it changes nothing it is not told; the gesture's, not the command's, so the
  same command by a key or a button is answered.
- **A function's call** (`runs.calls(fn)`: an added word's): a lane run or a group of the page's own plugin made in it
  before its first `await` is refused (`struct.command.outer-run`). Why: it would wait for the run that waits for the
  function; nothing else runs in that time, so no press is refused for it. After the first `await` it is not known from
  a press: it waits, and lands once the run ends or is stopped, a step of its own (accepted: a page's run is never
  dropped).
- **`narrow(scope, work)`** (`runs.narrow` for a feature): the lane run's reads judged in `scope` for `work`, then its
  own again; it narrows only (`file`, `link` < `url` < `person`, `host`, `script`), else `struct.command.scope-widened`.
  Why: an open reads as its file, whoever asked for it.
- **`scope()`** is the scope of the lane run in flight (its origin and what the read policy added), `undefined` between
  runs: the policy-checking asset manager judges every read by it. Why: one lane run at a time, so the lane's scope is
  the scope of every read it causes; a page has no async context.
- **`signals()`** is what ends an engine read made now: the signals of the lane run and of the runs it composes (one
  stopped stops the whole), an undo's, a snapshot step's, and the plugin's stop. A rollback comes after its run: only
  the plugin's stop ends its reads. A group's `fn` that writes the engine with no run of its own is ended by the
  plugin's stop and the policy's time. Why: a download that hangs held the lane, and every run after it, until its time
  was over.
- **Before the lane** (`StructCommand.before`): what a run does before it waits for the lane, for work that takes long
  and changes nothing: a file read. However it was started: the runner answers ui's `ahead` (ui › commands §4.7), which
  the menu, a form, a key and a host's run all pass. It is listed as a task, stopped by the run's Cancel and by the
  plugin's, and waited for by `settle`. Its answer is the run's `options.prepared`, disposed of once the run ended; what
  it throws the run fails with, at its turn. Not called for a run inside a group or another run, which has the lane, nor
  for a dry run or one refused already (by a guard, `when` or `check`): `run` does without it. A lazy part's command has
  it once its part is loaded, the first run too. Why: a download in the lane holds up every run behind it, and a link
  must not make the page read. It is called in the call itself, so what it does before it first waits is in the order of
  the calls. Its answer's `again(signal)` is asked after the run: true runs it again (one that made way for another that
  then failed), and the caller has the last run's answer. A load's wait for those before it, and an edit's for a load,
  are here too (plugin › Loading › A load under way).
- **What a run reads ahead changes nothing it shares**: a theme's properties, attached before the lane, are set aside
  until the run's turn (`features/look/kept-properties.ts`); one stopped leaves the structure's as they were.
- **A stop** ends a run at its signal. One whose work goes on 5 s later is given up: it is answered `aborted`, what it
  did is taken back, the lane is the next run's, and what it still brings is nobody's. What it does before the lane is
  not waited for at all. The plugin's end gives it 1 s, and never waits longer. Why: a command at fault, an extension's,
  must not hold the app or the page.
- **`StructCommand.unchanged(args)`**: the answer of a run that would change nothing, known at once, or undefined. Asked
  when no run is in flight or waits; answered so, there is no run, no task, no occurrence. Why: a page sends its state
  on every change of its own.
- **`runs.finish(work)`**: work every lane run (a commit or a group) does after its own, inside its transaction and
  step, before the step is recorded: what a feature keeps derived in the document (style layers' compiled cells). Why: a
  derived write outside a run would have no checkpoint and could land inside the next run.
- **The canvas's making**: while a canvas is made (plugin › Lifetime), a run whose `when` refuses for want of a view
  (`struct.view.none`) waits for it, after the guards, then `when` is asked again; `when` says it can run meanwhile, so
  its control is live and shows the run working. A dry run waits too; the wait ends with the run's signal. Not made: the
  refusal is `when`'s own. A command that works headless but does otherwise with a view (a camera moved, a snapshot
  applied, a session's thumbnail) says so by `usesCanvas(args)` and waits alike, then runs either way. A run that needs
  the canvas only at its end awaits `StructFeatureContext.canvasMade(signal)` there (MolViewSpec, a session's open).
  With no canvas being made nothing waits: headless is as it was. Why: every press is answered at once, whatever its
  work costs; never refused, or done to a pending camera, because it came early. By the code, not a list: a command new
  or an extension's is covered by its `when`.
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
  `struct.menu.prefix-taken`, a throw `struct.menu.prefix-failed`, each left out), read again when a lazy part loads;
  its `rowsOf(text)`: the parts' `menu.rowsOf(text, ctx)` in composition order, the rows of a plain text that is itself
  something to act on (an entry's id, plugin › Loading › Entries), by the text alone (a throw `struct.menu.rows-failed`,
  that part's left out; `ctx.failed(e)` says the same of some of its rows, the others shown); a command's own form by
  id, opaque (the viewer's view), found only while its command is registered.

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
  shared argument) and Styles (`representation.color-by`, `.color`, `.set-palette`, `.add-layer`, the quick styles' rows
  `structure.apply-style.<id>`), the families Scene's toolbar opens the menu at.

### Links

- A link and a snapshot's on-load commands run as origin `link`; only commands flagged `safe` run, and
  `config.security.linkCommands` (default `'safe'`; a list of ids or `area.*`) only narrows them. A refused link is
  `struct.security.link-refused`, its reason naming the command ("runs `data.load-url`: not allowed from a
  description").
- **An address, a file or a link writes and sends nothing**: a run of origin `url`, `file` or `link` of a command whose
  effect is `output` (`export.image`, `export.files`, `session.save`, `session.upload`, an extension's) is refused with
  the same code, a script's inner run too (`checkRunOrigin`). Why the effect: the rule is the command's, whatever text
  or dialect asked for it. The clipboard is no command's: only a press in a view writes it.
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
  cancelled drag, its runs put back) is no step and tells nothing. A command a transaction sends coalesces.
- **The view of a step not kept** (a run or a group that failed or was stopped, a cancelled gesture) is given back with
  the document: the selection and the focus are in no checkpoint, so each step holds them by reference before it
  (`CheckpointLevel.hold`). Given back is what the step took by making a structure again, and what its own view runs
  changed (a group's; a script's `select`), unless somebody else changed it meanwhile: a person's click stands. The
  focus gives back only what a switch took (not one its own runs moved, nor one of a removed structure), and the camera
  is left where it is (`script.run` puts back its own). Why: "the lines before were undone" is of all they did.
- **A step whose own view runs changed the selection gives it back** on Undo and Redo (a script's `select`; the
  `selecting-steps` level, as many as `config.history.limit`), unless it was changed since: then that stands. A run that
  is no step (a page's update) changes it as somebody else does. A step may itself go back past older ones (a page's
  update, to its start): what that gives back or takes of the selection is the step's own doing, so a failed update
  leaves what a script had selected.
- **A scene replaced** (a session opened or cleared, a MolViewSpec shown whole; not an app's `document`) takes its story
  and its view with it: the list of steps with its title, current step and pictures, the camera, the sequence's
  structure and zoom, as they were just before. They come back whenever that scene does: by Undo, by Redo (the new
  scene's, as they were at the Undo), and when the load fails or is stopped. Any other step but a load (The camera of a
  load) leaves the view and the story alone, wherever they are since. Why the exception to "the view is not undone": the
  view returns with what made it, and a story's steps over another scene replace it at the next one. The run says when
  (`runs.replacing()`, once all is read and before anything changes); what goes with a scene, a level says
  (`CheckpointLevel.ofScene`), and a checkpoint knows its scene.
- **The camera of a load**: a load that moved the camera itself (the canvas framed what came, or `frame-on-load` did)
  takes it back on Undo and there again on Redo, eased, where nobody moved it since (the `camera-loads` level, as many
  as `config.history.limit`); a camera that was the canvas's own is so again. One a person, a command or another run
  moved stays. Why: the load moved it, not the person, and Undo left them looking at where it had been.
- **What plays stops** (`CheckpointLevel.still`) before an undo, a redo and a scene replaced: the story, a step's
  animation. A step still being shown is given up: its reads end, the document and the current step are as before it
  (`runs.showing`), neither its animation nor its links run, and its run answers `changed: false`. A load beside the
  story gives up such a step too, and nothing else. Why: it played on over the scene that came back, and a server that
  does not answer held up Undo.
- **Undo is a command**: `history.undo`, `history.redo`, `history.go { step }` (the position after `step`; `0`, before
  every step: History's Start), effect `history`. Refusals are `blocked` from `when` with their code:
  `struct.history.nothing-to-undo`, `…nothing-to-redo`, `…too-old` (past the kept checkpoints, EC-131), `…unsafe` (a
  change outside commands, `history.invalidate`, EC-133); a move to the latest step `struct.history.latest`, to an
  unknown one `struct.history.not-in-history` (`history.go`'s `check`: `invalid`); `history.go`'s `when` refuses while a
  change runs (`…unsafe`) or with nothing to move (`blocked`), never a failure.
- **Outside it** (`unrecorded(options)` of `@molstar/struct-plugin/extension`, for a run or a group): no step, and the
  steps, Undo and Redo stay as they are; its answer says `undoable: false`; one that fails is taken back all the same,
  an inner run is its outer's. Not an option by name: any caller's (a link's, an agent's) could hide a change from Undo.
  An undo or a redo asked for while one is under way waits for it, each in its turn, instead of being refused. It ends
  nobody's gesture: a drag stays one step, and what the hand holds is written again after it, until released (not a
  command that `addsUp`). Only for who says a state of its own whole and says it again after each undo and redo (a
  page's scene), since a checkpoint holds the one of its time. Why not `invalidate`: a person's Undo would end at every
  update of the page.
- **A step says who made it** (`origin.pressed`: a person's press, as the run's `pressed`), so a page can end Undo at
  what it made itself (viewer › Hosts › Panels alone, Undo).
- **Bounds**: `config.history.limit` steps keep their checkpoint (the history's `checkpoints`, its capacity raised to
  it; 0: no undo; no whole number: `struct.compose.invalid-config`); past `config.history.maxCheckpointBytes` over all
  they hold (`boundCheckpoints`: the trees by their cells, the story and its pictures of a scene that was left, once for
  each, the archives only undo holds, the files only steps hold), the files go first, the oldest step's before a newer
  one's, then the window shrinks, the oldest "Too old to undo", said once (`struct.history.checkpoints-dropped`,
  EC-132); it grows back when one more fits; no per-step budget turns undo off. A restore slower than
  `config.history.applyBudgetMs` is said (`struct.history.slow-step`) by the label of the step undone or redone, a
  failed run's by its title.

- **Files of a step** (`security/kept-files.ts`): a checkpoint holds the files its cells had, in memory
  (`AssetManager.keep`; an archive's are `MvsxArchives`', and one of those let go of is read by opening its file again:
  what was not brought back says so), from before the first cell of a run changes. A restore, a failed run's rollback
  too, reads from them and asks no server; one whose files did not fit reads again, and Undo's answer names them ("Undid
  Clear scene. Read again: 1cbs.cif"). A load asked for by anyone reads its address anew, whatever a step holds. Why: a
  scene was lost to an open that failed once its server was away.
- **Reads of a restore**: a restored cell may read its file again (security › Reads again), and fail to. An undo, a redo
  and `history.go` are ok all the same, for the step is moved: the message and `data.notRestored` name what is missing
  ("Undid Remove structure. Not brought back: 1crn.cif (…)"), beside an issue (`struct.history.not-restored`); a cell
  that had failed already is not missed. The rollback of a failed run or group says it in that run's answer, beside its
  own error. A Cancel ends the reads of a move and leaves it done, what was stopped named alike. A cell a restore did
  not make is made anew by the next one, whatever the step (the state alone evaluates no cell that did not change), and
  is missed until it is there. Why: a refused step could be neither redone nor undone.

### Step labels

- **A target in words** (`commands/target-words.ts`: `targetWords`, `nodeWords`): a node by its row's name ("Polymer",
  "1CBS (2)"), never its ref, in a step's label, History's target beside it and the menu's target field, its typed text
  and its refusals (`TargetFormat.label`); the ref stays what is sent.

A step says what was done to what: a command naming a target and a theme or a style returns its run's `label` from the
one words module (`commands/step-words.ts`: `StepWords`, `colorWords`, `inSentence`; loaded with the first step that
needs it, off the app's start), and `target: ''` (the target is in the label, not repeated beside it):
`representation.color-by` "Color all by secondary structure", `representation.set` "Show polymer as ball & stick",
`representation.color` "Color ligand red", `representation.add-layer` "Add transparency layer to water" (no article
before a kind: it reads for every kind), a cleared value (`'clear'`) "Clear transparency on water", "Clear color on
ligand", a targeted `structure.apply-preset` "Apply polymer cartoon to 1CBS" (untargeted or over `all`: "Preset:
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
`restore`, and `hold` for the view state a step not kept gives back, `ofScene` for what goes with a scene, `still` for
what plays; a feature adds one through `ctx.checkpoint.add`). Its size estimate is the tree's cells × 90 bytes (the
engine's snapshot of 10,000 cells retained 0.86 MB). Why not the engine's JSON snapshot: it costs time and heap per step
for what the persistent tree already holds.

**Marks** (`ctx.checkpoint.mark(name)`, `backTo(name)`; a feature's and an extension's): the document as it is at a
point of a run, to go back to in a later run: the tree and every level, as a checkpoint. For what says a scene from its
start and wants only its end anew (a script in a page: its structures stay read).

- **By name, one a name and a part**: marked again, the older one is gone; all go with the plugin. The mark itself is
  never given out. Why: a value somebody keeps would keep its tree, and all it holds, for as long; a name forgotten
  costs one tree at most.
- **While a run or a group has the lane**: elsewhere both throw. Going back is one of the run's changes: part of its
  step, undone with it, taken back when it fails. It makes no step itself.
- `backTo` answers false where there is no mark: its caller starts from the beginning.
- A mark is no part of the document: an undo leaves it, and one made in a run that then fails stands for a scene that
  never was, so its maker makes it again.
- What a person did since goes too, as by an undo: whoever goes back says so.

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
  none: `?`, mod+S, mod+O, Escape (`focus.escape`) global; B and alt+←, mod+A, F, R on the canvas; the story's ← →
  (global), Space, `,` `.` and the canvas's V (Select or Interact; W A S D, Q E, Page Up and Page Down are the camera's:
  Canvas › Camera, Keys) are their commands' own), then the behavior's `table` (command id → a key, a list, or `null`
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
  commands §6.1, `tell`; `models.keys.refusedFor`), but an arrow's or another that moves or scrolls.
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
atoms, with a `structureHash`), `node`, `per` (each structure's own part), `combine` (union, intersect, subtract),
`around` (a radius, whole residues by default), `live` (`selection`, `focus`).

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
  names like `HOH`, `REA`, `CA`, `1CBS` read as queries first.
- **A residue's bare name** (`HEM`, `A:10-20, ZN`; any case) is an address where a loaded structure has that component
  and nothing else read the text: a chain, a keyword, a saved name, an added word and the default language win. Else the
  error says how that language writes it (`resn HEM`). It needs no query language. Why: it is what a person reads in the
  structure and types.
- **An example is read**: one in a placeholder or a hint is a target this composition reads; a field over a structure
  gives that structure's own (`selection/examples.ts`: a range of its first chain, its first ligand).
- **Parse once**: a query is compiled when read, never run; a broken one is `struct.target.invalid-query` with its
  offset (EC-5); one whose text has a word nothing has says how to add it (Added words). A command's `check` reads and
  resolves its target (`targetRefusal`), so a broken query or an ambiguous target is `invalid` on its field before the
  run. Compiled queries are kept by (language, text), but for text naming a named selection.
- **The normal form** (`normalize`): keywords, addresses and queries compiled to an expression; unions and intersections
  flattened and sorted; live forms, nodes and bundles kept. `key` is its JSON: equal targets resolve once. `print` gives
  the text back where one exists (a query only in the default language). `addressOf` also writes a pick's exact atoms:
  the shortest of `A:12`, `A (ASM-2):12.CA`, `label:B:7` and `@<structure>: …` that reads back to exactly them, checked
  by reading it; undefined where none does (two atoms of one name, past 16 ranges). `nameOf` is the short name of a
  target ("HOH 333 · Chain A"), several residues in the selection's words.
- **Live parts are read when stored** (`snapshot`, EC-279): a component, a named selection, a focus hold what the
  selection or focus selects then, never a live reference; an empty selection read so is `struct.selection.empty`. A
  node, anywhere in the target (inside a `combine` too), is its own target in its structure: unless the target names its
  structures, the stored one keeps those its live parts were read in (a node's, the selection's or focus's own). Why: a
  component's selection read alone would reach every current structure. What is other atoms in each of several
  structures (their numbers, a saved name, the selection over two) is stored as `per`; a component and a layer take
  their own structure's part (`snapshotPer`, `asQuery`), and a layer whose structure has none refuses it.
- Components compile what the engine reads itself (static keywords, MolScript) to its own types and the rest through the
  reader (`compile`): addresses, other languages, extensions' keywords, `around`.
- `Loci` never appears on the main entry's types; the plugin's features use the engine's atoms internally.

### Names of structures

One reader, `selection/where.ts` (`structuresCalled`), for commands, targets, addresses and page parts:

- A structure is named by its ref (`@ref` too), its number (`#1`), its entry or its label in any case, or the name its
  row shows ("1CBS (2)"). An entry or a label that several have is all of them in a target, which the run's message
  says; in a `structure` or a list of them it is refused with the choices (`struct.scene.ambiguous`), never the first;
  so is a `node` by a label that several have, with their refs.
- Whatever a hint offers is taken where it is given: two of one name by their numbers alone (`Write #1 or #2`), never by
  the name that was refused.
- In a text it comes before the place: `1CBS: A:45`, `#1: ligand`; `#1` alone is all of it. ChimeraX's own `#1/A:10`
  stays ChimeraX's. In an object it is `structure`, `structures` or `per`.
- What `describe()`, `scene.describe` and a refusal print can be pasted into any command. Why: who reads the scene as
  text has no other way to point, and a second form is a run that fails.
- A page's parts refuse a number: it would follow what a viewer showed before.

### A where

What a command takes as a target is `TargetInput`: a `Target`, or a **where** (`Where`, `src/selection/where.ts`), what
a part says a place with: a text, a place in either names, `{ around, radius }`, MolQL, or a list of them (either). So
`e.at` of a click goes into a command as it is. `readInput` is its one reader, the parts' too (`whereTarget`).

- **An object is told by its own keys**, a target's (`select`, `structures`) or a where's, never by trying one and then
  the other: keys of both, or of neither, are refused with a line to write (`struct.target.unreadable`). Why: a slip in
  one would be answered with the other's mistake.
- **A step says it in words** (`where-words.ts`: "residue 45 of chain A", "within 5 Å of ligand").
- A list whose members name different structures is `per`, each structure its own part.
- What a page's part refuses and a command takes stays apart: a structure's number (`#1`) depends on what was loaded
  before, so a part refuses it. `@molstar/parts-extension/parts` has the types alone, never this code.

### Places

A place as plain data (`src/selection/place.ts`): `event.place()` gives a pick as `{ at, component }`, and
`plugin.targets.place(place)` reads either back as a `Target`.

- **`at` is in the author's numbers** (`{ structure, chain, residue, insertion, name, atom, copy, … }`), as a paper has
  them; **`component` in MolViewSpec's names** (`label_asym_id`, `label_seq_id`, …), its selector as it is. Why both: a
  person's table has the first, a document the second, and a page that guesses which it holds is wrong by an offset.
- `structure` is the entry's id, in any case, or a node's; none: the current ones. A pick says the node's where the
  scene has another structure of that entry. `copy` is the assembly's operator.
- **An atom in several places** (alternate locations) says the one picked: `alt` in `at`, `atom_id` in `component`
  (MolViewSpec has no field for the location).
- **A `residue` alone is the one with no insertion code**, unlike an address, which takes them all. Why: a place names
  one thing, and what goes out comes back in as the same atoms.
- **`residues`**: a list is those residues (`[45, 60, 72]`), a range its two ends (`{ from: 45, to: 60 }`, `'45-60'`),
  both allowed in a list. Why: `[45, 60]` as from and to was sixteen residues to who meant two, and nothing said so. A
  range has the insertions in it; a number of a list is as `residue` is.
- A number written as text is that number (`residue: '111'`, `'52A'`: a form's value); a value of another kind is
  refused by its field.
- The two kinds mixed, an unknown name, none at all, a structure that is not there: `struct.target.invalid-place`, which
  says what may be written.

### Rows

What is loaded as plain data (`src/selection/rows.ts`, of `/extension`), for a page that has no `@molstar/model`:
`residueRows(plugin, where?)` and `atomRows(plugin, where?)`, a row each in the files' order, of every structure shown,
or of those a place names; none given, everything.

- A row's `at` is a place (above), so it goes back in wherever one is taken; a copy's row names its copy.
- A residue has `name`, `kind` (`polymer`, `ligand`, `carbohydrate`, `water`), `code` where it is of a polymer, and how
  many of its `atoms` were asked for; an atom `element`, `b`, `occupancy` and `position`, **where it lies in the
  picture**: a move of the structure is in it. Why: a page measures between two structures as it shows them.
- Coarse units have no atoms, and no rows.

### Resolution

- **Per structure**: in the structures a target names, a node's own, else the current ones (plugin › Scene › Current
  structures). Each compiled form's atoms are cached by (key, structure version), least recently used past
  `config.targets.cache.size` (256): a repeated target (a layer, a hover label) costs a lookup. The cache holds no
  structure: its entries go with it (an undo makes another), the file's bytes behind it too. Live forms, nodes, bundles
  and combinations holding them resolve each time.
- **Numbering**: addresses read author numbering (`config.targets.numbering`: chain, number and insertion code as papers
  print them); `label:` or `numbering: 'label'` reads label numbering. **Where a residue of a named chain has two
  numbers, or a chain's letter is another chain's in the file, what read a typed address says which it took and how to
  say the other** (`numbers-read.ts`, `targets.numbersRead`): the message of `selection.set` (and `add`, `remove`,
  `intersect`) and `focus.set`, and `not-found`'s ("13 atoms selected, by author numbers, chain A [C in the file]
  (label:C:100-102 reads sequence numbers)"; "…, chain A [B in the file] (label:A:3 reads the file’s chain ids)"), the
  target field's completions (a row a reading, with what it selects) and its hint when nothing matches. The other form
  is the same digits of the same chains, each by its other id; where only the letter tells the readings apart, the same
  letter. Where nothing is there and the other numbering has it (a letter that is a chain in one of them only), the
  answer and the hint say what that selects ("'D:3' selects nothing in the structure, by the author’s chain ids
  (label:D:3 selects 3 atoms, by the file’s chain ids)"; the reverse for `label:`). No other form where the syntax has
  none (an insertion code, a number below 1, the author's under `numbering: 'label'`). Why: the sequence's ruler may
  show the file's numbers, and a person types what they read. A number two residues share selects both unless the code
  is given (EC-270). Forms: `A`, `A:12-40`, `A:12-40.CA`, `A:12A`, `2` (an entity), a list, read permissively (`A/120`,
  `A 120-130`, a trailing comma, the rows' long dash: `A 120–130`), and one copy of a chain in an assembly, as the words
  name it (`A (ASM-2):12`); a chain alone reads as an address only in capitals, so a lowercase word stays a query. In a
  list, a bare number or range after a chain's residues is of that chain, and of its copy (`B:120,248,273`,
  `B:120-130, 248`); with none before it a bare number is an entity (`2, B:12`; `A, 2`), a bare range no address. What
  is printed names the chain each time. A part of a list that selects nothing where others do is told, never dropped in
  silence: by the runner, for every command (Commands › Runner, What a target leaves out), and first in the field's
  completions (`targets.emptyParts`).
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
  `helix` and `sheet` the engine's computed secondary structure, as a text or an expression that reads it does, `ss H`):
  `targets.prepare(target)`, awaited by `selection.set` (and `add`, `remove`, `intersect`), `focus.set`, and every
  component made (`ensureComponents`: `component.add`, `representation.set`, the focus's component, a preset's) or layer
  written (`representation.color`), for the structures in scope. Resolution stays synchronous and reads what is
  attached: a command's `check` (`targetRefusal`), hover, the look's layers and themes, the measurements, `resolve` /
  `resolveLoci` from code and the API's reads see nothing for `helix` or `sheet` on a structure nothing attached it to
  (no cartoon, no sequence band, no command above run on it). A resolution of such a keyword is never cached (attaching
  does not move the structure's version). Why: a command's `check` resolves synchronously; attaching is an async
  computation (DSSP).
- **Languages** are composed (`StructFeature.targets.languages`): MolScript is built in; `QueryLanguages` brings PyMOL,
  VMD, ChimeraX and Jmol from `@molstar/struct-query-language`'s transpilers, which its module alone imports (in the
  start, not fetched at the first query: reading a target is synchronous, a command's `check` reads it), so a minimal
  plugin carries none and MolScript (`src/selection/molscript.ts`) imports no transpiler. The default language
  (`config.targets.defaultLanguage`, `pymol`) where it is not composed is refused by name (`struct.target.no-language`),
  never read as MolScript. Why: an error about another language than the one written. A MolScript text that is a value
  (a word, a sum) is refused as it is read. PyMOL text may name a named selection, else an entry of the scene by its id
  in any case (`1cbs and chain A`, `model 1cbs`), else a target keyword that needs nothing attached or selected
  (`protein`, `water`): a target's words mean the same alone and inside a query. A text that starts with a parenthesis
  is MolScript where it compiles or its head is a MolScript symbol, else the default language's group. What PyMOL text
  cannot say is an error naming the place and what to write instead (`query-language`, `transpilers/pymol/explain.ts`).
  An object from untyped code that is no target is `struct.target.unreadable`, saying what one looks like. The page of
  selections in the docs (`selections/pymol.md`) is run by `src/selection/_test/pymol.test.ts`.
- **A text may be another in each structure** (`QueryLanguageEntry.perStructure`: ChimeraX's `#1`, its `sel`): read
  whole for its mistakes, compiled for each structure where it is resolved or stored, the expression kept, never the
  number. Numbers a text names choose its structures, so a target of one is never ambiguous; a number nothing has is an
  error that lists those there are. A selection printed for ChimeraX has its structure's number where that alone reads
  back to the same atoms. Why: MolQL runs over one structure and knows no other, and what is drawn must not move when
  structures come and go.
- **A name is its atoms**: a named selection saved in some structures is nothing in the others, inside any text of any
  language too, which is then another in each; all of its structures gone, an error. VMD's and Jmol's grammars ask for
  no names, so the reader gives them the saved ones as words, where the language has none of that name.
- **ChimeraX's text in another language's place** is an error that says to write `chimerax:` before it (`/A:45`, `@CA`),
  where it finds atoms: only an error's words, what reads is read as before. A language's prefix inside a text is an
  error: it starts a whole one. ChimeraX's documentation is what it is read by (`chimerax-selections.md`, run by
  `src/selection/_test/chimerax.test.ts`); it was not compared with the program.
- **The order of a name in a query's text**: the language's own word, an added word, a named selection, an entry of the
  scene, a keyword.
- **Ambiguity**: a target meant for one structure (a focus, a measurement's point) that selects atoms in several is
  `struct.target.ambiguous` on its field, `data.structures` and `data.allowed` naming them (`config.targets.ambiguous`:
  `ask`; `all` takes the first). A target that names its structures is never ambiguous.
- Nothing selected is `struct.target.not-found` where a command needs atoms (a selection operation, a focus, a camera
  move), with what was searched.

### Added words

A word that no language has, or that one has and the transpiler does not read, is added from outside
(`src/selection/added-words.ts`): `StructFeature.words`, a lazy part's `stub.words`,
`plugin.targets.addWords(owner, words)`. One of `select` (a selection's text or MolQL), `values` (rows), `value` (a
function of a residue), `run` (a command, which the command language runs: its `_spec` §4.5).

- **One door**: a part's words, a page's and a mounted extension's go through `addWords`, all or none, and give back
  what takes them out. An owner's word added again replaces its last, which comes back when the new one is taken out (a
  lazy part's stub's words, when the part goes).
- **A chunk of its own** (`word-registry.ts`), loaded with the first word: `addWords` is waited for, creation and a
  mount wait for their parts' words, and reading a text stays synchronous. A word used while it is being added is an
  error that says what to wait for. Why: most plugins add no word, and all pay for the start.
- **Grammars are made once and know no added word**: each asks the call's lookup (`TranspileOptions.words`) at a word,
  and reads what follows as the language writes it (`site active+binding`, `site active binding`). Why: a grammar a
  plugin costs a millisecond or two, and lets a word change how the language's own are read.
- **A comparison compiles to the residues that satisfy it**, plain MolQL atom groups by chain and number. Nothing is
  attached to a model, no symbol is registered. Why: what is drawn, a session and a MolViewSpec export need no word; two
  plugins showing one model cannot meet each other's values. The price: what is drawn does not follow new rows
  (`struct.component.older-word` says so when a word is added again).
- **A component is what it draws** (`drawnTargetOf`): its text while that still reads as what it was made from, else
  that: an expression kept in its target's tag beside the text (`was`), whatever an eye hides of it. `@node`,
  `component.list`, a color and a modify go by it. Why: rows change, a word goes, and an action on a component acts on
  the atoms seen. A content hidden keeps its expression the same way. A selection saved by name is no drawing: it is its
  text, read when used, and follows the word.
- **A function's values** are read once per model (weakly kept), and a text that uses one is another in each structure
  (`isPerStructure`): compiled for each where it is resolved or stored, never kept compiled, never tied to an entry's
  id. Why: two files share an id, and what is loaded changes. A Promise, or no value in anything loaded, is an error.
- **No value** (`null`, `''`, not a number) is in no comparison, `!=` neither. The row that names more counts (atom,
  then chain, then insertion code, then entry), of two alike the last; a row without an insertion code is every residue
  of its number, one without `entry_id` is in every structure. Rows are in one naming; a field nothing reads is refused.
- **A name is refused** where a language it is read in, Mol\*'s keywords or another owner has it
  (`struct.compose.duplicate-word`), and a selection cannot be saved under one. A `select` is read when it is added,
  with the keywords and the other words and never a selection or an entry; what does not read, or is made of itself, is
  `struct.compose.invalid-word`. Why: a text means one thing on every page, and a mistake shows where it was made.
- **An unknown word names the nearest one**; the call that adds it, with the word in it (`howToAdd`), is the error's
  detail and hint (Reporting › Errors). Why: whoever makes the page is told where to define it, and a person who typed
  it is not answered with an API.
