# Struct\* plugin: loading and data

Part of the specification indexed in [README.md](README.md).

## Loading

Every load is a command of the `data-loads` feature (`src/load/`, `src/features/data-loads/`): `data.load-entry`,
`load-url`, `load-data`, `load-files`, `load-trajectory`, `download` (v5's `Download` transformer at the tree's root:
the data node only, nothing parsed), `run-action` (an engine action of the tree's root, by id or name). Why: the UI, a
host and a link load by one path, with one undo step and one result.

- **One step**: a load is a `commit` run whose work is a group joined by its own signal, so what it composes (a
  representation preset, a session, a MolViewSpec) is the same step; a failure restores the checkpoint, nothing
  half-built (EC-51). One that opened a session or showed a MolViewSpec whole replaced the scene: a step whatever its
  cells' refs (a session's come back under their own) and however little it shows, so Undo brings the scene back, and
  its story and view with it, as a failure or a stop does (plugin › History, A scene replaced). A session with parts
  missing is not "Loaded": the message names them, as a warning ("Opened s.molsx without 1CRN (…)", `missing`), with
  Undo, and Retry where a read failed. What a load runs (`load/runs.ts`, `pipeline.ts`, `files.ts`) is loaded at the
  first load.
- **Exactly one source** (EC-244): `ids`, `url`, `data`, `files`, a trajectory part's `url` or `file`; none or two is
  `invalid`, `struct.data.source`, naming the field. The typed args say so too (a `TrajectorySource` is a URL or a
  file).
- **With its canvas being made** it reads and checks at once and applies when the canvas is there; with none, its camera
  and canvas settings are kept for one attached later (plugin › Canvas › Camera, A snapshot's camera with no view).
- **Every read through the read policy with the run's origin**: a URL is judged by the run's origin before it is read (a
  refusal is the load's result with its code), then read by the engine's manager in the lane run's scope. Redirects fail
  closed (the policy's `error`) until the network port judges each hop.
- **The result** (`LoadResult`): `made` (the new scene nodes by kind), `structures`, `skipped` (an entry or URL loaded
  already, EC-50: said, nothing loads, no step, unless `copy: true`), `issues` (a partial success says the count and the
  first). `data.load-files` adds `opened` (what each file became).
- **Loaded already** (`ofUrl`) is said only of what is there to be seen: a structure, a map, particles or a shape made
  of the file, or of what depends on it (a trajectory of a model and coordinates). All of it hidden, it is shown again,
  a step of its own. A file outlives its structure when something else was made of it (a unit cell, on the model): then
  the structure is built on it again, nothing read, on the model that is there. A file only parsed, as asked, is loaded.
  Why: "loaded already" over an empty scene left no way to the structure but a copy. Hidden in part (a component, one of
  two copies), it is there and what is hidden stays so. Asked for by a person's press, a structure that is seen comes
  into view as Focus does, its way back too (`focus.behavior.loaded-already`, by `skipped[].refs`; no step); a script's
  or a page's call only gets the answer, and a map, which has no Focus, is only said. Why: a person who loads it means
  to see it; a page's camera is the page's.
- **Structures**: the hierarchy the loads build (`default`: the first assembly, else the model; `model`; `all-models`,
  or `models: 'structures'`, a structure per model, F-TRAJ-5), or an extension's hierarchy preset (**Hierarchy**: a
  catalog preset of `kind: 'hierarchy'` with a `command`, run in the load's group with `{ trajectory, params, visuals }`
  and answering `{ structures }`, their look its own; listed in the loads' choice of it, **Build as**, by its title:
  wwPDB's Chemical Component); another is `struct.data.no-hierarchy`. **v5's properties nodes** in every hierarchy, the
  built-ins' and an extension's: the model's custom-properties decorator after each model (`all-models` and the CCD
  hierarchy collapse it, v5's) and the structure's after each structure, v5's params; all the models' chains in one
  engine build and one commit (v5's builder helpers commit each cell: 1CRN × 100 models all-models, about 43 ms either
  way, the nodes free). Why: a custom property (ANVIL's settings, SB NCBR's charge set) is set as a param update of its
  node, so its undo and a session are too, and the engine recomputes what reads it; a node a load lacks (MVS, an older
  session) is inserted at the first set. A property a node's params do not name was never set through it, so it reads
  its defaults: v5's two transformers (`plugin/core`) set one the params no longer name (an undo of its first set: a
  lazy part's property is registered after the load, so the load's params never name it) or a node taken out names back
  to its defaults, and skip one whose owner unmounted. A stub's `session.properties` loads its part for a session whose
  node names one. An extension finds a node with `propertiesNodeOf` (`engine/properties-nodes.ts`), through the
  decorators above it: a move or a superposition inserts its conformation transform between the structure and its
  properties node. Then `structure.apply-preset` (when the look is composed) with `preset`, else
  `config.presets.defaultRepresentation`. A load's engine updates reach the scene at its transaction's end, so the load
  derives its structures first (`StructSceneModel.deriveNow`).
- **Entries** (`load/entries.ts`): ids in one text or a list, commas or white space, shorter than
  `config.data.minIdLength` dropped unless numeric (EC-53). The sources are v5's `DownloadStructure`'s, server by server
  and file by file (`config.data.entries`): PDB (PDBe with its `variant`: Updated (bcif), Updated, Archival; RCSB PDB
  with its `encoding`; PDBj), PDB-IHM (`encoding`, a PDB-IHM id padded to `PDBDEV_`), SWISS-MODEL, AlphaFold DB
  (`encoding`; its prediction API read first, the file its `bcifUrl` or `cifUrl`, a version suffix dropped), Model
  Archive, PubChem. A source is one template or one by provider (`url`, a host's plain source, read instead of
  `servers`), or `servers`, each one file or a choice (`{ arg, default, files }`); templates take `{id}`, `{ID}`,
  `{id_lower}`, `{id_hash}` (the PDB's divided folder: the id's second and third characters from the end, as wwPDB
  hashes both forms) and a load's values (`{detail}`). The server is `provider`, else `config.data.providers.pdb` where
  the source has it, else its first; one the source lacks is `struct.data.unknown-provider`, never a fallback. An id is
  letters, digits, `_`, `.`, `-`, never `..` (`struct.data.bad-id`, `field: ids`), checked before and after a source's
  `idOf`. A PDB id has two forms: the extended `pdb_00001cbs` is asked for as `1cbs` (core's `shortPdbId`, the `idOf` of
  the PDB's entries and X-ray maps; PDB-IHM's too), since PDBe's density server, PDB-IHM and ChannelsDB answer only
  that; one with no short form (`pdb_1000axyz`) goes as written, and a download's name keeps what was written.
  `entryOf(text)` (`load/entry-ids.ts`) says which source a text alone names: a PDB id or an AlphaFold DB one
  (`AF-P04637-F1`), a PDB-IHM one (`PDBDEV_00000012`), never a bare UniProt accession, which is a protein, not a
  structure. **A source says which texts are its ids** (`reads(text)`: the id, or none; the built-in ones over `entryOf`
  and `accessionOf`, AlphaFold DB's taking an accession too), so an id typed in the command menu is its first row ("Load
  1JJ2 from PDB"), and so is a web address whose name ends as a format the app reads ("Load model.pdb from files.test",
  `features/data-loads/menu-rows.ts`; "Open session …", "Open MolViewSpec …", with "(replaces the scene)" while
  something is shown). The row of digits alone is a guess, not highlighted; an address the read policy refuses is
  disabled with its reason; a long name is cut in its middle and a long host at its start, so whose it is always shows;
  a source whose `reads` throws loses its own row. A pick is the person's `data.load-entry` or `data.load-url`; before
  it nothing is asked, so a row does not say the entry exists. Why the source's: a host's own database is typed the same
  way, and one without `reads` (PubChem's bare numbers) claims no text. An entry named twice in one load, in either
  form, loads once, the other in `skipped`; the step is named by the short id, as the scene names the structure. A PDB
  id its server answers 404 for is `struct.data.entry-not-found`: it names another PDB server and PDB-IHM (its `action`
  in the Log), and asks neither. Why: an integrative entry (8zzc) is at PDB-IHM alone and its id does not tell, and a
  server changed unsaid hides where data came from. Why: an id must never change the template's path, query or host.
  Each download is named as v5's (a file's `name` template, PDB-IHM's `labelOf`: "PDBe: 1tqn (updated cif)", "RCSB PDB:
  1tqn (bcif)"). Maps (`config.data.volume.sources`) are v5's `DownloadDensity`'s the same way, by v5's ids, in its
  order, `pdb-xray` the default: PDBe's X-ray maps (`type`: 2Fo-Fc, Fo-Fc), the EMD and X-ray density servers
  (`pdb-emd-ds`, `pdb-xray-ds`: PDBe, RCSB PDB, `detail`), then EMDB's files; the plugin's earlier ids (`xray`,
  `emd-ds`) are accepted (`VolumeSourceAliases`). Why: v5's details as they were (the author's rule).
- **Params** (`features/data-loads/params.ts`): each load's params are v5's action's, flat, with v5's labels,
  descriptions and defaults (a source's example id is the ids' default, as is `data.download`'s URL: a form starts with
  it; `isRequired`, so a run that names none is refused and never loads the example), following `source` and `provider`
  (`reshapes`). They are the one definition: a form draws them (Home arranges them in v5's shape, viewer › Home), a
  host's args are checked against them. v5's `options`: `type` (the structure type before a model is read: auto, model,
  symmetry mates, symmetry by indices or by assembly; it wins over `assembly`), the representation preset (`preset`),
  `asTrajectory` (every mmCIF entry one trajectory, one blob read; on a source not of mmCIF files each entry loads alone
  and the result says so, `struct.data.no-trajectory`), `visuals` (`false`: no preset, no reader visuals). The type's
  groups carry v5's common params, the bonds the engine's providers' choice, and `symmetry-assembly`'s generators v5's
  editable list; the preset options keep their groups. `data.load-url` is v5's `DownloadFile`: its format the registry's
  first by default, then `zip` (each file of the archive) and `gzip` (the file inflated), both opened by the files
  dispatcher, `auto` an added option; `binary` (v5's `isBinary`) false by default, `auto` added. `data.download` is v5's
  `Download`: `url` (its example the default), `label`, `isBinary` (hidden while `asResponse`), `asResponse` (true),
  `decompress` (auto); it reads through the read policy as any load and makes one data node, no scene node and no
  `loaded` (its result `ref`; the step is a change); a bare data node is not a load of its URL (EC-50). A trajectory's
  parts (`model`, `coordinates`) are v5's `LoadTrajectory`'s: a URL or a file (its picker taking the part's kind's
  extensions, v5's `accept`), a format (v5's first of the part's kind the default, `auto` added), `binary` for a model;
  `box` is the plugin's own, a host's (v5's `LoadTrajectory` has none: v5 gives a trajectory its boxes from an `.xsc`
  opened after it, which `data.load-files` does too). A value a form would not offer (a list of ids, a preset with
  params, an unknown source) widens its param, so the command's own check refuses it with its own code. `testing`'s
  `v5LoadActionParams` gives v5's actions' params over a plugin's engine, for tests that compare field by field. A URL's
  value is text from code and an `Asset.Url` from a form or the param's default: the checks and the runs read either as
  its text.
- **`data.add-trajectory { model, coordinates, label?, preset? }`** (v5's `AddTrajectory`): a model or topology and
  coordinates the tree already has (its form's selects list them by label: what a `data.load-trajectory` or a read of a
  file left), as a trajectory: one step, its first model's structure built as every load builds it (v5's properties
  nodes, Loading › Hierarchy) and the preset. A ref that is neither is the form's own refusal (`invalid`).
- **PDB and GRO** are every loading composition's (the minimal's too): `data-loads`' `init` registers them with the
  engine (`load/formats.ts`).
- **Trajectories** (the `trajectory` feature): a model or a topology plus coordinates, periodic boxes optional (NAMD
  `.xsc`), one step. Its readers (PSF, PRMTOP, TOP, DCD, XTC, TRR, NetCDF, LAMMPS, XSC) and the rest of v5's structure
  files (CIF core, PDBQT, PQR, XYZ, LAMMPS data, MOL, SDF, MOL2: PubChem's entries are MOL) are registered with the
  engine by `init`, from the feature's own import (`formats.ts`), so the minimal composition carries none.
  `trajectory.set-frame` (viewing that rebuilds the frame's data: `replacesData`), `play`, `stop`, `set-options` (v5's
  trajectory animation's params, flat, its defaults: `mode` `loop`, `palindrome`, `once`; `direction` forward or
  backward, a loop's or a single pass's, a backward one from the last frame down, as a single pass started at its end
  runs from its own first frame; `timing` `fixed`, a pass in `secondsPerPass` (1 to 120 s, v5's), `computed`, a frame
  each 1/`targetFps`, both skipping the frames a late tick missed as v5's phase does, or `sequential`, every frame at
  most `maxFps`; `playbackOptionParams`), `get` (read), `set-periodic` (a commit: whole, box, no jumps, off; no box:
  `struct.trajectory.no-box`). Playback steps on the clock port, outside a command, and skips a tick while a lane run or
  group is open (its frame would join that step); one frame update in flight, the latest asked wins (EC-111); one frame
  has nothing to play (EC-110). `plugin.models.trajectory` says what plays; `plugin.models.frames.of(structure)` each
  structure's frame (`{ frame, frames, periodic? }`, one frame without any; `periodic` when its frames have a box), read
  again at each write of the engine's data while some structure is asked for: what a frame row and the canvas bar show.
- **`loaded`** (plugin › Behaviors › Events) after a load that made something. A load that composes an open (a session,
  a MolViewSpec) leaves out what that open made: the open announced it with its own camera. Why: one event a thing made,
  so frame-on-load and properties-on-load run once. Its `camera`: the load set the camera itself, or its caller does
  (`setsCamera` of the run: a script that loads, then zooms).
- **Out of view** (`load/out-of-view.ts`; `loaded`'s `outOfView`), beside a camera somebody placed: a person's own load
  is shown (`frame-on-load` eases out to everything), unless they moved the camera since they asked; a script's, a
  page's, a file's leaves the camera, and its message ends "; out of view", its result has `outOfView`, the viewer
  offers Frame. In view is: the whole sphere in the frame and, where the camera clips what comes (`clipsWhatComes`),
  between its planes, or over what was there with the camera on it; a map beside a structure always is. Why: who loads
  something means to see it, and a page's camera is the page's.
- **Sizes before reads**: a file's `size` and base64's decoded length are checked against
  `config.security.bounds.dataFileBytes` (1 GB) before anything is read or decoded; detection sniffs a file's first 64
  KiB only; the dispatcher reads one file at a time.
- **`data.run-action`** runs engine actions, which may read around the asset manager: offered to `person` and `host`
  runs only (`struct.data.origin-refused`).
- **The chunk** of the runs is fetched at the first load; a failed fetch is `struct.data.chunk-failed` and is fetched
  again by the next load (`lazyChunk`).
- **Load actions** (`plugin.models.loadActions`, Home's wells): the built-ins whose command is composed (Load structure,
  Open files, Load density, Load file, Load trajectory, Load data (`data.download`), Paste data (`data.load-data`)),
  then the features' and the eager extensions' `loadActions` in composition order.

### Lazy shows

A show whose code loads first and its hide (`sequence.show`, `move.start` and `move.end`) go through one `LatestShow`
(`commands/latest-show.ts`): the last asked wins. A call is compared with what was asked last (`asked`), never with what
shows; one another replaced does nothing and says so; the same asked again waits for the first. Why: compared with what
shows, a hide pressed while the chunk loads answers "already hidden", and the thing appears after it.

### A load under way

A load reads its files before it waits for the lane (plugin › Commands › Runner, Before the lane), so a slow server
holds up nobody else. `commands/loads.ts` (`LoadsModel`, `plugin.models.loads`) has the loads asked for and not landed.

- **Which**: a command whose `loads(args)` names what it brings ("1TQN"; `StructCommand.loads`): every `data.load-*`,
  `data.download`. Not one inside a group or another run (it has the lane), a dry run, a document of an app (`document`:
  one queue a name, below), nor a session's open.
- **What is read ahead**: the addresses a load knows from its arguments, an index's (AlphaFold DB) then the file it
  names, through the run's own judged assets (`ctx.assets`), held (`holdFiles`, `load/hold.ts`) until the run ended: its
  cells take the held bytes. The engine's own fetch is never used for it. Each address is judged by the policy first,
  and again in the lane, where the cell's grant is recorded; a refused run or address reads nothing. Why: a session's or
  a link's load would make the page ask any host. A bound (`maxBytes`) is a reader's: held bytes serve each that takes
  as much. A read that failed fails the run with the load's words; nothing is asked for twice.
- **What a structure fetches** (a validation report, tunnels, an assembly's symmetry, a computed property, what a color
  theme reads) is read before the lane the same way, and attached there: it is in no document. It is no load: no order,
  no row of its own, its failure is the run's.
- **In the order asked**: loads read at once and enter the lane in the order of their calls; one waits until each before
  it landed, failed, or was stopped (the policy's time is over). Why: a page that loads A, then B has A first whichever
  server is faster, so numbers, colors and what a preset aligns to do not change from run to run.
- **An address in words** (`locationName`, core's `util/location-name`): the file's name, else the host, else "File";
  "pasted data" for a `data:` one; where the path names no file, with what of the query does (`get?id=1cbs`): only
  parameters known to name a file or an entry are shown, the rest is "…", for any other may be a secret. Two files that
  are still alike are numbered in a plugin (`addressName`: `get?… (2)`); an address signed again is the same file. What
  every label, task, message, step and row of an address says (`loadSubject`, the engine's `Download` too); a location
  told whole is `redactLocation`'s (plugin › Security › Redaction). Why one function: a password or a token in an
  address is shown nowhere, whatever part of it holds one (a parameter of a path, `;jsessionid=…`, and an address
  encoded twice too). At most 120 characters.
- **What a person sees**: no node before the bytes are there. `loads` lists each: `label`, `state` (`reading`, `waiting`
  with `after`, the load before it, or for its turn alone, `building`, `stopping`, `failed` with `message`);
  `cancel(id)`, `retry(id)` (the same run, with the rights it had: never more), `dismiss(id)`. A failed one stays until
  dismissed, tried again, loaded by another run, or the scene is replaced. It is in no document, session or step. The
  viewer's rows: viewer › Scene, Loads. `shown(roots)`: the scene's top nodes without those one is building.
- **While it is built** its task says how far (`Building`, cells made of those to make) at each of the page's turns
  (plugin › Security › Bounds), and a stop is heard there.
- **Stopped** (Cancel, Undo, another scene): `stopping` at once, until what it did is taken back. A run whose work does
  not end is given up (plugin › Commands › Runner, A stop): its row goes, the next goes on.
- **Undo**: a load is a step when it lands, in the order it lands. Undo while one reads stops it when nothing was done
  since it was asked for (the last asked first), else takes back what was done; a stopped load leaves no step and no
  redo. Why: the last thing a person did is what Undo takes back.
- **An edit that needs what is loading waits for it** (`struct.load.missed`):
  - with nothing loaded, any run that needs a structure (`needs: ['loaded-structure']`) waits for the first load; a
    setting and the camera do not;
  - a run by **code** (no press, not a behavior's) that names no structure waits for the loads the same origin asked for
    before it: one that needs a structure, or is given a target ("chain A", "selection"). One that names a structure
    there (its `structure`, a node, an address with its entry: `/1cbs//A`) runs at once. A person's loads are never
    waited for by code, nor code's by a press. A group waits whole. Why: `load(); color('chain A')` not awaited meant
    the structure it loads, and did so while a load held the lane; a person means what is on screen.
  - a script (`StructCommand.actsOn`: the text that says what it acts on) by code waits for every load its asker asked
    for before it, as a group; by a press for those its text names. It is compiled against what is there then.
  - of two loads of one name, one stopped and one landed, the run goes to the one there; it is refused only when none
    landed (`firstMissed`).
  - a run that **names what a load brings** waits for that load alone, of the same asker's, a press too: its `structure`
    (any param of the `structure` format, plugin › Commands, The adapter) or an entry in its target, by the names a load
    is known by before it lands (`loadNames`: its label, its ids however written, its files' names). A `structure` that
    is not there and nothing brings is refused at once. A lazy part's command is not refused for it before its part
    loads (ui's `awaited`). By the param's format, no list of commands: one new or an extension's is covered.
  - What the run reads ahead (`before`) is read after what it waits for: it is about that structure.
  - A load it waited for that failed or was stopped refuses it, naming the load: "1TQN could not be loaded, so nothing
    was colored. Name a structure to change another." (`StructCommand.nothing`, the words in the middle.) Why: it would
    color the structure that was there before.
- **A scene replaced** (`StructCommand.replacesScene`: a session opened or cleared, by a file or an address too, a
  story's step shown or played on to, `runs.replaces`) stops the loads asked for before it, and waits for none; one
  asked for after lands after. In a group or another run it does so once that is done, not when it is taken back. A
  session saved meanwhile has none of them.

### Formats

`plugin.models.formats` (`FormatRegistry`, `load/registry.ts`) lists what the plugin reads now: the engine's readers
(its registry is the truth for them, mirrored), then the composed features' and eager extensions' `formats` (the
session's `.molsj`, `.molsx`, `.molj`, `.molx`), then a lazy part's `stub.formats` (`lazy` until the extension host
marks them `loaded`, EC-57). A feature's format of an id the engine also reads is the feature's. The list is read again
when the engine's readers change (a feature's `init`, a runtime).

- **Detection**, in order: the format given (not `auto`); the name's extension (`.gz`, `.zip` looked through; several
  formats on one extension chosen as v5 chooses, after the first bytes are read: the engine's readers in its auto order,
  the first whose `isApplicable` takes them, so a `.cif` of fractional coordinates is CIF core and `.lammpstrj` the
  coordinates; then a feature's by its sniffer); the first bytes (each format's `sniff`, the engine's text CIF,
  BinaryCIF, PDB, SDF, MOL2 and CCP4 told by theirs); else `struct.data.unknown-format`, listing the known formats
  (EC-52).
- **A format another command opens** (`StructFormat.command`: `session.open`, `data.load-mvs`) goes to that command with
  its source, in the load's group. A map goes to `data.load-volume` when the volume feature is composed (plugin ›
  Volumes); a particle list's read params are the load's `params` (plugin › Particles).
- **A lazy owner's format** loads its owner first, then the file (F-LOAD-10, EC-54); an owner that cannot load fails the
  file `struct.data.lazy-format` naming the owner and why, nothing made; a later file retries.
- **A category nobody knows** (a format's own, or its reader's when the format gives none, with no `visuals` to draw by)
  fails the load, `struct.data.unknown-category`, naming the words it may be; not a format declared `other` by its
  owner, nor with `visuals: false`. Why: the load would say it worked and show nothing.
- **A read that fails** is `struct.data.load-failed` saying what was asked for (the entry's label, else the file's name)
  and why ("PDBe: 9xyz: Download failed with status code 404"): the engine reverts the cell and its reason with it, so
  the load hears the reason as the cell fails (`read`, `src/load/pipeline.ts`).

### MolViewSpec

The `mvs` feature (`src/features/mvs/`, in the default composition): `.mvsj` (JSON with a tree) and `.mvsx` (a zip
holding `index.mvsj`) as formats, and `data.load-mvs` (`url`, `data`, `file`; exactly one, EC-244) running
`@molstar/mvs`'s loader on the engine. The runtime comes with the first load (`load.ts`, a chunk of its own), its engine
part (`MVSRuntimeRegistry` and the `MolViewSpec` behavior) as a lazy engine part (plugin › Engine › Lazy parts), undone
at the feature's disposal. Why: the minimal composition carries none of it.

- **Options**: `snapshots` (`replace`, or `append` to the engine's list, which the story follows: plugin › Session ›
  Snapshots), `firstSnapshot`, `camera` (`keep`, else the document's), `extensions` (`config.mvs.extensions`, on),
  `partial`, `background` (of a step that names none; else white, MolViewSpec's own).
- **`partial`**: a cell that fails is an issue (`struct.mvs.node-failed`, the topmost failed, with its address) and the
  rest is there; so for each step of the story shown later (`models.snapshots.missing`). Why: a page still tells a story
  whose one file is gone; the default stays all or nothing, for a load a person undoes.
- **The document as it came** (`LoadMvsResult.file()`, not with `document`): a `File` of the bytes read, by its own name
  or `story.mvsj`, `.mvsx`. Why: a Download gives what was read, neither read again nor past the policy.
- **One step**, in the load's group; `loaded` with the document's camera (`LoadEvent.camera`) unless `camera: 'keep'`. A
  cell the document builds that fails fails the load, `struct.data.load-failed`; a text that is not a MolViewSpec is
  `struct.mvs.invalid` (EC-58).
- **Every read through the read policy with the run's origin**: the document's `url`/`uri` params are asked as the run's
  reads before it runs (a refused one is the load's issue, nothing half-built), then read in the run's narrowed scope.
- **MVSX**: its entries are read as `arcp://<archive>/<path>`. The archive's id is added to the security part's
  `archives` when the plugin opens it; the policy grants `arcp:` for those ids only, any other is `location-refused`.
  Why: an `arcp:` URL is the archive's own reads, never another's or a guess. Its files are held (`MvsxArchives`) while
  the scene, the story or a step that can be undone or redone names them, then let go of; what only those steps hold is
  bounded by `config.history.maxCheckpointBytes`, the oldest gone first, said once (`struct.history.archive-dropped`).
  Why: an undo past a second archive reads the first, and an archive is as large as its files. What names them is found
  string by string, each object once, no text made of a step: frames share their parts, so a story as one text can be
  longer than a string. Its `index.mvsj` is not held: it is read once.
- **What a story's text and commands name** (`![](a.png)`, `!play-audio=a.mp3`, the on-load commands;
  `load/described.ts`): a relative address is against the document of the step told (`models.snapshots.sourceUrl`; the
  engine entry's `sourceUrl`, which the runtime sets, an edit and a retake keep, and a step added beside takes). In an
  `.mvsx` it is an entry of that archive by its whole path (`@molstar/mvs/archive-entry`: `./`, `../` that cannot leave
  it, percent-encoding, accents apart as a Mac zips them); else a bare name is a file of any folder of it, as 5.x found
  them; one it lacks fails, `struct.mvs.not-in-archive`, and is never looked for beside the page. Of a document that is
  no archive it is an address beside the document, read through the policy as a file's. One given as data says no
  address: as the page's, never a held file, another story's or the person's. Of a story still `coming` it is asked of
  that one's archive (`tryResolveUri`'s `from`), not of the shown one's. No password of the document's address is on the
  entry (`withoutPassword`): it is written in every saved state. The entry's `sourceUrl` names the archive, so its files
  stay as long as the story. Why on the entry: the text is a person's to edit and export, and says what they wrote.
- **Names the runtime leaves to the app**: the color themes a document's color nodes name (`molstar_color_theme_name`,
  `names.ts`; under a `volume_representation`, a volume's) are registered through the look before the load (plugin ›
  Themes › On demand); one it cannot register is the load's issue (`struct.mvs.names-missing`) and drawn with the
  default. Why: a name the engine lacks is drawn by the registry's default (a secondary-structure cartoon in chain
  colors).
- **Refs that find nothing**: a value that names a node by its `ref` (a theme's `volume: { ref }`), with no such node in
  the scene shown, or one it cannot depend on (itself, a node made from it, a cycle), is drawn without it and is the
  load's issue (`struct.mvs.ref-unresolved`; `State.unresolvedNames`). In a later step it is a warning of the engine's
  log, as when what it names is removed. Why: the default color looks meant.
- **A step's canvas is the runtime's** (its reset to the engine's defaults, then the document's `canvas` node), shown
  through the look model (plugin › Canvas › Look and device): the picture is the document's, as in Mol\*.
- **A document of an app** (`document: '<name>'`; `@molstar/mvs`'s `loadMVSDocument`, its load.md §7, whose rule it is):
  a load under the name again writes what the document says differently from the last, and leaves the rest: what
  commands and people made or changed, the focus, the selection, the story. Why: an app writes its scene again as its
  own state changes.
  - A load of a file, without `document`, replaces everything, as ever. `retry`, `readAs` and `structuresApart` without
    it, and `snapshots`, `firstSnapshot` or `copy` with it, are refused (`struct.mvs.document-options`); so is a story
    (`struct.mvs.document-story`).
  - **Structures apart** (`structuresApart`): its structures go on in the palette one after another, also those of one
    load (session.md, Several structures). The caller's word that the document was built for this scene (parts, a
    builder given to a mount), never the document's text. Why: without it a published one looks as it was made.
  - **Whose reads**: a file's, as any document's. `readAs` (`url`, `person`, `host`) is the caller's word that it wrote
    the document itself; never wider than its run (`struct.command.scope-widened`). `person` and `host` reach the
    private network. Why a word: a document an app took from elsewhere must not read as the app by default. A cell that
    is not as the document says it (load.md §7, Trust) reads there by its own grants, else as a file
    (`PolicyAssetManager.whileSaid`). Why: a session somebody sent has cells under the document's name. An update by
    another right than the last evaluates again each cell it says as before that read what it may not, or was refused
    (`readAgain`). Why: else the scene of a stranger shows what the app's own read, by naming the same address.
  - **Read before the lane** (`beforeMvs`; plugin › Commands › Runner, Before the lane): the document is read and
    checked, then its files are read, held by the asset manager, which has each once. What an archive or a theme names
    is found, and read, in the lane.
  - **One queue a name** (`updates.ts`): an update has its number from the call, once its rights are checked and before
    it reads anything. One that is read and valid stands for those before it: they stop their reads, but for those it
    needs, and wait. Its run ends well: they answer `overtaken`, ok and no change. It is stopped, refused or fails,
    after it wrote too (what every run does last, the commit): they go on, their files read again, and nothing of it is
    left. One read later than a newer was applied is overtaken too. So the last one sent that can be shown is shown. A
    run in a group is outside the queue: it has the lane, is never overtaken and overtakes none. Why: a slider sends
    more than can be shown, and must neither restart a download nor fail; and the last good state must not go with a bad
    one.
  - What was asked with one that waits passes to the newer: `retry` always, `camera` only when both name the same camera
    (the newer's own word first). Why: `keep` is said of a camera, not of the next one.
  - **The same again** costs nothing: with the last source (equal text or bytes, of which a copy is kept, so one changed
    in place is seen) and options, its record in the tree, no issue then, nothing failed or due since and nobody else
    working, the answer is `changed: false` at the call (`StructCommand.unchanged`), no run; one that is stopped is
    `aborted` all the same. The copy goes with the document's record.
  - An update that changes nothing is `changed: false`, no step. Updates given one `gesture` are one step.
  - One that is not valid is `struct.mvs.invalid`: the node by the kinds above it, what is wrong; nothing printed.
  - A node that fails is an issue of every answer while it fails (`struct.mvs.node-failed`, its ref the source, the
    address it reads), once in the Log; the rest is there. Why: an app's other parts do not depend on it, unlike a
    file's.
  - Nodes that look alike, one with what others put on it: `struct.mvs.document-twins` when which is which was a guess.
  - `loaded` comes when something new was made, not for a recolor; its `camera` says whether the document moved it.
  - An `.mvsx`: each file addressed by its own bytes and path. Why: one that is the same in the next archive is not read
    again.
  - A canvas attached later, or an undo to a record from before there was one: what waits is written then, no step, an
    image of it read as the document's (plugin › Security › The canvas's images). A session's record waits for its
    document's next update.
- **Parity** (`_test/parity.test.ts`): each step of each example story (`examples/mvs-stories`, offline) draws as on a
  reference engine (`DefaultPluginSpec` and the `MolViewSpec` behavior): each representation's type, params and themes,
  the view's look and the look model's; a difference kept is listed with its reason.

### A scene in a page

What says a whole scene is a `SceneSpec` (`scene-spec.ts`: `is`, told by shape alone, `example`, `open`); a page's
`mount` (viewer › Hosts › A scene in a page) shows one, whichever it is. Internal until a second document format wants
it.

- **MolViewSpec's** (`mvs.ts`, `@molstar/struct-plugin/mvs`) is `data.load-mvs` with a `document` of its own name, the
  origin the page's: an update is that of A document of an app. Its runtime and schemas load with the first scene.
- **A session's** (`session-scene.ts`, `@molstar/struct-plugin/session-scene`): `{ session }`, its bytes, text or
  address, or an address ending in `.molsx` or `.molsj`. It is `session.open`, unasked, so it replaces the scene; the
  same one again is no work. Its features (`sessionFeatures`) load with it: what the viewer saves, a page can draw. Its
  steps are a story's, by `snapshot.*`. Nothing is laid over it: a page goes on by commands. Why: the cells of a session
  are nobody's to compare with a document's.
- What it says is no step (`unrecorded`: plugin › History, Outside it); the mount says it again after an undo and a
  redo, the frames held until it is whole (`holdFrames`: else the picture of the page's old scene shows for one). A
  flavor's every commit of the page's is one: a step of the page's between a person's takes their Redo away.
- The time a document was written (`metadata.timestamp`) is no difference. Why: a builder run at each render writes
  another.
- A story of several scenes is an issue that says how to show it: one scene has no player, and half a story shown
  silently is worse.
- **An extension's flavor** that becomes a document (`@molstar/parts-extension`) asks for `MvsFeatures` and has from
  `/extension` what a document does not find itself: `entryFile` (an entry's address by `config.data.entries`, AlphaFold
  DB's index read; the file is the document's read), `entryMissing` (the message of a PDB entry not there) and
  `structureOfNode` (the structure a node became, by the node's `ref`), `placeOfStructure` (where it lies now). Why: a
  second table of sources would answer differently from `data.load-entry`.
- **Whose a change is**: `tree-changes.ts` marks the scene before a command and compares after (`changesSince`: the
  nodes made, and each that was there with what it was and is; `returnToMark` puts all of it back, `putBack` what nobody
  changed since), so a flavor knows what a page's own code did whatever that code says of it. `movedBy` is whether a
  person moved a structure since it was placed.
- What a flavor may give and ask beside `show`: `Scene.about(ref)` and `beside`, words for `describe()`;
  `SceneSpec.areas()`, what a scene is written with (the parts its entry exports, MolViewSpec's nodes from their
  schema), for `describe({ can })`, its code loaded then; `SceneHost.touched(then)`, the person's first touch;
  `ShowWhen.restored`, an undo went past this scene and what it made may be gone.
- `ScenePluginSpec` is the plugin of a scene: the minimal one, a pointer's selection, focus and hover, and every canvas
  part, those that smooth the edges from the start and the others lazy. Why: a document may ask for any effect.

### Opening files

`data.load-files` is the one dispatcher (`load/files.ts`): a `.gz` file is inflated first (within the file bound) and
named without it, as by its address; each file detected by its name, else its first bytes, before anything loads; then
in one step the first session (the others said, `struct.data.sessions-dropped`, EC-56), then the MolViewSpec files (one
load: the later files' steps appended, or only the first, `struct.data.mvs-dropped`), then the data files, then the
SeqViewSpec files (`data.load-svs`, when the `sequence` feature is composed; after the data, so they link to what the
gesture loaded), then the scripts whose format's command is composed (an extension's: the command language's
`script.open`, which puts the script in its console and runs nothing, EC-289). A script whose command is not composed,
or a format whose command is not, is `struct.data.unsupported-file`; an unknown file is an issue and the rest still load
(EC-55); nothing loadable fails as the first unknown did. A session sets the camera itself (`LoadEvent.camera`).

## Sequence

The `sequence` feature (`src/features/sequence/`, the default spec only): one Seq\* viewer per plugin, made headless at
its first use (`plugin.models.sequence.viewer()`) from a chunk of its own (`runtime.ts`), so a plugin that never shows a
sequence loads none of Seq\*; a UI mounts this viewer. Why headless and in the plugin: the link, the sequence commands
and SeqViewSpec loading work with no UI (a host, a test).

- **Viewer**: the plugin imports `@molstar/seq-viewer/headless` only (Seq\*'s headless entry: the viewer made with no
  target, the ports' types, the structure link, the core's entries a headless spec lists), never its views or its
  default spec (which lists the UI's parts). The composition is the plugin's: the seq runtime, what the band draws with
  (`LettersRegistry`) and the composition's parts (Parts); the hover, navigate, select, addressing, editing and groups
  behaviors (a group's header is drawn for any spec with one, so a press folds it); no story; its assets read as Loading
  says. Its jumps (a focus, the way back at its end, Fit) ease over the camera's `transition.durationMs`, a cut under
  reduced motion (the platform's or the device setting's). Why: a focus is one act, and a band that jumped while the
  camera eased read as two.
- **Parts** (`Sequence.with({ parts })`, by the canvas's rule: plugin › Canvas › Parts): the layer types and layouts of
  Seq\*'s past the band's own, for a SeqViewSpec that asks for them, named as the part (`features/sequence/parts/`
  `rings`, `pairs` with the bridges, `grid` with matrices, `rows` with logos, `regions`: its code in the start; `all`),
  as its lazy loader (`lazy`, `AllLazySequenceParts`) or not at all. A part is a `SeqExtension`, so another package's is
  one too; a loader has the extension's id, its title and the names it `draws`. The default spec has every one lazy (a
  few SeqViewSpecs need one, and all are 75 kB gzipped); the feature as it is has none, so a bundle that names none has
  none.
  - **Files** (`parts/files`, `FilesPart`): the readers of what a spec's `source` points to (records, BED, GFF, FASTA,
    VCF, bigWig, …), always named as the part: the names of its formats are in the start and each reader is fetched at
    the first source of its format. Why: a context's formats are set as it is made, so no format can come late. A page's
    own format is a part beside it (`examples/p53-genome`).
  - **A source not read** (refused, not found) is the load's issue once Seq\* says it before the load ends, and Seq\*'s
    own (`viewer.store.issues`) after.
  - **When**: a spec asks by a layer's type, a view's or section's layout, a bridge, a name in the extension's namespace
    or its id in the spec's `extensions`. `data.load-svs` waits for its parts before it sets the root (never drawn
    without them for a moment); any other change of the spec (an edit, an extension's track) loads them as it is made
    and is drawn again when they are there (`viewer.extend`), `settle()` waiting.
  - **A failure** (`struct.sequence.part-failed`) is the load's issue, or in the log, and the rest is drawn; the next
    load fetches the part again. **One left out** (`struct.sequence.part-missing`) names what cannot be drawn and
    `Sequence.with`: Seq\* says it only as it lays out, which no headless load does.
- **The band's structure** (F-SEQ-2): `sequence.show { structure | null }` (`view`, safe) describes a structure to
  Seq\*: each polymer entity a sequence (position `p` is `label_seq_id` `p + 1`; an id the entity lacks an `X`), each
  polymer chain a unit of the complex `/data/structure` (its `label_asym_id`, author chain, operator when the chain has
  copies, observed runs), a view of its letters. `sequence.behavior.follow` (on) runs it for the focused structure and a
  load's first structure. A description is the view's: no step. A structure removed clears the band (`structure` none,
  the description gone); `sequence.show` of a structure not there is refused (`struct.scene.not-found`). The last root
  given wins: a show (or clear) whose sources open after a later root was given (a show, a clear, a SeqViewSpec, a
  restore) sets nothing more; and the last show asked for wins while the viewer's chunk loads (Lazy shows;
  `models.sequence.asked` is what a switch reads). Why: hidden before it was drawn, the band answered "shown already"
  and then appeared. Why the last root: a re-show out of band (a track's extension loaded, the secondary structure
  computed) ended after a later show and took the band back.
- **The structure to come** (`models.sequence.coming`): while a load that `sequence.behavior.follow` will show builds
  its first structure with polymers, its ref (`band(ref)` is the band it will have); none again once it is shown, not to
  be shown, or taken back. The sequence's code is asked for with it. Why a state of its own: `structure` is what is
  shown, and says so only after the load.
- **On demand** (`config.sequence.onDemand`, off; a page's `mount` has it on): nothing is shown and none of Seq\*'s code
  asked for until `models.sequence.want()`, which whoever has a place for the band calls (`sequenceBandShown`,
  `mountSequenceBand`, `mountSequence`); it shows then what the follow would have shown last, and follows from there on.
  A command that shows one, or a reader of the viewer, makes it wanted too. Why: every page with a picture loaded 0.5 MB
  for a band that few of them show.
- **Track names** (`config.sequence.trackNames`, off): Seq\*'s label column beside the band. Why off: the band is the
  structure's chains, named on the ruler's line; on, for a page's own view, whose rows are told apart by their names.
- **Link** (`describe.ts`, the side `structure-side.ts`): a `StructureSide` per linked structure over Seq\*'s
  `linkStructure`. A table from Seq\*'s units and positions to the engine's units and elements is joined once per
  structure (by `label_asym_id`, and the operator when the unit names one; a unit's position `i` is `label_seq_id`
  `start + i + 1`) and looked up per message; a new version of the same units (a trajectory's frame: same ids, hierarchy
  and elements) rebinds it in place, never rebuilds the table or the document (F-SEQ-7). Out of Seq\*: its hover as
  `hover.set` from the `sequence` surface, its clicks on a residue or a feature as the `sequence` surface's click
  gesture (the composition's select behavior with `clicks: 'pick'`, the side's `pick` with the modifiers held and the
  click's count: `input.gesture` with its atoms, so the pointer input makes them a target at the selection's level and
  the bindings decide it as the canvas's, its double click `sequence.dblclick`; Events › Bindings; Seq\*'s own
  double-click on a residue unbound, its own clicks never fall back to a set), its unobserved residues inert
  (`selection.unobserved: inert`: no hover, no drag paint; nothing was modeled there; the band's lens is over them),
  what Seq\* selects itself (a drag, a key) as `selection.set` (`selection.clear` when it clears), a click on nothing as
  the surface's click with no target (`pick(null)`: the focus, else the selection), its jumps to a Location as
  `focus.set`, each run as `person`; its Escape unbound but a drag's (`view.keys`: `selection.clear` none), so the key
  is the plugin's (`focus.escape`, plugin › Focus › Escape: the focus goes before the selection there too); into Seq\*:
  the hover model's current hover (not the `sequence` surface's; one that stands when the link is made is told then, as
  the selection is), the selection's atoms of the structure, the focus in it (cleared, or moved off the structure, the
  band returns to where it was before the first of the focuses, unless a hand moved it since, Seq\*'s `focus.cleared`;
  so too when a switch ended it, its structure being shown still; gone with its structure, or with another entry in its
  place, it is told as lost and the band stays). A focus made in a structure the band does not show turns the band to
  it, zoomed as the link is made; the band turned to another structure gives the zoom back first (its axis is another),
  and one turned back goes to the focus again. Echoes are the link's to drop (by value, Seq\*'s `linkStructure`); the
  side filters none, so a selection cleared and made again in 3D lights the band. A link that ends (another assembly, a
  structure gone, the band closed) leaves the selection and the focus as they are, and the next shows the selection
  there is (Seq\*'s Host link, The start, The end). What is focused is marked while it is, on `struct-focus`
  (`FocusChannel`, the theme's accent, "Focused"). The marks (Interaction › Channels) light the band too: the side's
  `onChannel` gives the union of every owner's marks of a tone in the structure, as Seq\*'s highlight channels
  `struct-mark-primary` and `struct-mark-secondary` (`MarkChannels`), the secondary less the primary (one tone a
  residue, as in 3D), named by the marks' `name` ("Aligned range") in its legend when every mark of the tone carries the
  same one (owners that differ, or a mark with none: the loci are all theirs), else "Marked (primary)" and "Marked
  (secondary)", each in its tone (`CanvasModel.markTones`, the engine's defaults without the canvas feature), sent again
  when a tone changes. A frame rebinds; only a scene change (a structure added or removed) walks the structures again
  for an unlinked SeqViewSpec. Measured at 50,000 residues (20 chains): described in 5.5 ms, the table in 3.3 ms, a
  hover's lookup 1.3 µs (3D to the band) and 0.7 µs (back).
- **Size gate**: Seq\*'s (`config.sequence.syncLimits.hover`, `select`: its `DefaultSyncLimits`) on the band's
  positions, and the same limits again on what reaches the structure, every copy counted (`lociOfTarget`: 100 positions
  of a row standing for 60 copies are 6,000 residues; past them whole chains, or nothing with `skip`). Why: the limit is
  on residues reaching the structure; Seq\* sees one row. A row's copies share one join and one index set a hover (no
  list and sort a copy: `link.quick.ts`, 24 KB a hover down to 5 KB). A structure of more than
  `config.sequence.syncLimits.residues` (50,000) polymer residues links whole chains only
  (`plugin.models.sequence.wholeChains`, the band's "whole chains" line).
- **Loading** (F-LOAD-8): `data.load-svs` (`url`, `data`, `file`; exactly one, EC-244), formats `svsj` (a SeqViewSpec
  tree as JSON, its root `spec`) and `seqx` (Seq\*'s archive, read by its `readArchive` with its bounds). One step (a
  spec loaded is a change even when no scene node is made): the structures an archive carries open as files
  (`data.load-files` in the load's group), then the spec, then the link. A complex links to a loaded structure that has
  every polymer chain it names and, when it has a name, that entry id; one matching nothing loads anyway, is said
  (`struct.sequence.unlinked`, `plugin.models.sequence.unlinked`) and links when the structure arrives (EC-59). The
  model's issues are the load's (`struct.svs.issue`); a text that is no SeqViewSpec is `struct.svs.invalid`.
- **Reads** (plugin › Security › Files): a document's sources are read as its file's, never as the person who dropped it
  or another run's origin. A JSON spec's locations (its sources' `uri`, `index`) are asked once for the whole file
  before anything changes (`fileScope`), then read through the read policy as `file` with the hosts that allowed
  (`policyReader`); an archive's reads stay in it: a name that is no entry fails, never read elsewhere. Where a document
  reads (its archive, its scope) is part of the `sequences` checkpoint: an undo, and a load failing after it set them,
  bring the previous one back.
- **History** (F-HIST-2): one stack. Seq\*'s history port is the plugin's: an edit runs as `sequence.edit` (a `commit`
  run: one step labelled by the edit, logged, refused while the history is busy, `struct.sequence.edit-refused`), its
  commits counted by the `sequences` checkpoint level (the spec's commit and what the band shows); a refused patch fails
  the run, which restores the checkpoint. A whole root the plugin sets (a description, a load, a restore) is never a
  change outside the history; one Seq\* makes outside any run invalidates the earlier steps (`invalidate`). A restore
  brings back a loaded SeqViewSpec, or the description of the structure the band shows now (its edits); otherwise the
  band keeps the structure it shows, else the one saved, else the first loaded, else nothing (an undo never moves the
  band). A load redone shows its structure, as it did (`sequence.behavior.follow`). An edit during a lane run (a slow
  load) joins that run's step (plugin › History, the runner's rule): undone with it. An agent's turn or a gesture is the
  run's `gesture` (`sequence.edit` coalesces): one step; the plugin has no `agent` origin, so an agent's edit runs as
  the person's.
- **Band** (`band.ts`, eager and small; Seq\* loads only when the band shows something): per structure the chains shown
  (`label_asym_id`), apart (a section a chain, the chain a block of it: named on its ruler's line, as together; a
  section of a unit alone is a strip with no name) or together, the tracks in order (the built-in ones `ruler`,
  `letters` and `secondary`, named Ruler, Residues and Secondary structure; default all three, in that order) and the
  letters' scheme (Seq\*'s, by name; `default` the alphabet's own). Together is one section of the complex, a block a
  chain (`copies: 'each'`, never Seq\*'s merged `×N` block: Seq\* merges every chain with copies, two included, the
  plugin only past `CollapsedCopies`, its row joined to the copies by the link) on one row under one ruler. A chain of
  `CollapsedCopies` (10) copies or more (an assembly's: one chain under its operators) is one block for them all, its
  first copy's row naming no operator, labelled with the count (`A ×60`): the link joins it to every copy, so its hover
  and its selection (the one click model) mark every copy it stands for; Every chain apart is a section a chain, its
  copies collapsed as together (a section a copy would be 18,000 on a 60 × 300 assembly); distinct chains of one entity
  stay blocks of their own. Why: sixty blocks of one chain read wrong together, and a row that stands for sixty copies
  marks them all (the author, 2026-12-01: "selection too, mark all copies"). The secondary structure is `ranges` rows
  (positions `label_seq_id - 1`, `category` helix, strand or turn), an element of Mol\*'s computed assignment where the
  structure has it, else the model's own (`struct_conf`, `struct_sheet_range`; a file's bends are turns, a computed
  one's are not), described only while its track is shown. It is a provider as an extension's (`track-secondary.ts`), so
  it is read, followed and said as theirs (Tracks, Following). Rows are computed once a chain's copies (its entity and
  invariant id), a node a unit on it (`secondary-u<i>`), the copies sharing their rows. Why on the unit: a node on the
  molecule is every unit's of it, so an element hovered would light every copy (a residue lights one); the collapsed
  copies above keep the nodes few (an assembly of 60 copies is one unit). A structure whose files say no assignment gets
  one attached (the cartoon's own computation, made once; DSSP), its `prepare`: its row is empty until it is in (a
  settle waits). Why: the band shows what the cartoon draws, and a file without helices and sheets is not left blank.
  Why the complex on one row: Seq\*'s complex layout is the band's point (the author: chains on one track as a complex,
  not a line each). The text view (the `text` and `compact` styles) is one section of the complex, its column centred
  (`align: center`), its lines whole groups of 10 (Seq\*'s default `group`) across the width, one numbering (each line's
  first and each group's end; the band's ruler track left out of it, its ticks would crowd them); it has no `height`:
  the host's room fills it (Seq\*'s `setFillHeight`), and `compact` shows it in Seq\*'s compact density
  (`setTextDensity`), the view's choice as the style is. `plugin.models.sequence.chains(structure)`: its polymer chains
  (`label_asym_id`, author id, entity description), each once in its order, what `set-chains` takes (a checklist's rows;
  cached by the structure's data); `chainsOf(structure)` the same as a state, read again at each write of the engine's
  data (one asked before its data waits for it; a structure gone leaves none held), and `shownChains` the shown
  structure's. The band's commands are the command menu's Sequence group (`sequence`).
  `sequence.set-chains { structure?, chains: 'all' | ids, apart? }` (a chain the structure's polymers lack: `invalid`),
  `sequence.add-track`, `sequence.remove-track`, `sequence.set-tracks { structure?, tracks }` (the tracks in order, one
  step: Show all; an unknown track: `invalid`), `sequence.set-colors { structure?, theme, params? }`: each a `commit`
  (`plugin.models.sequence.bands`, the `sequence-bands` checkpoint level, restored before `sequences` so a description
  made again reads its band), the structure the band shows described again; `structure` defaults to it (none shown and
  none named: `struct.scene.not-found`); a band set for a structure not shown waits for it. `sequence.set-style`
  (`none`, `text`, `tracks`) and `sequence.set-legend { visible }` are the view's (`view`, safe;
  `plugin.models.sequence.style`, `legend`, never saved; the legend off by default), as are `sequence.set-lens` (Lens),
  `sequence.set-numbering` (Numbers) and `sequence.fit` (every section whole again; greyed while none is zoomed,
  `plugin.models.sequence.zoomed`): the UI that mounts the viewer draws them. A described structure has two views of one
  description, tracks first and `text` (lines of letters) second, the text view one section of the complex whatever
  `apart` says (one more section, never every chain's again); the style shows one (`viewer.view.show`), so a style is
  never a change of the spec. Why: the spec is the document (the `sequences` level); a view's run must not move it.
  `sequence.follow { on }` is `behavior.set-enabled` of `sequence.behavior.follow`. The scheme's name is not checked
  (Seq\*'s registry is not in the headless entry): an unknown one is drawn as Seq\* draws it.
- **Lens** (`sequence.set-lens { on?, place?, positions?, values? }`, `plugin.models.sequence.lens`): the residues at
  the pointer drawn large, by the UI that mounts the viewer. On by default, at the pointer (`pointer`; `under`: a row
  under the tracks), `positions: 'auto'`, values on; what is named changes. Why on: a chain in a band is too narrow for
  its letters, and what is under the pointer is what is asked of it. What the built-in tracks say in it is the plugin's
  (`plugin.models.sequence.cells`, `cells.ts`, by Seq\*'s `TrackCell`): the number in the person's numbering
  (`config.targets.numbering`), muted after it which it is and the other where they differ ("136", "author · 43
  sequence"), the residue's component name with its class, the helix, strand or turn with where it runs (one number an
  end, the ruler's: Numbers; none where an end has no such number); read off the link's table, a residue not modeled
  said so, a system it does not link left to what Seq\* reads. The name and the numbers are `residueWords`
  (`selection/words.ts`), the hover label's too: one residue is said one way. Its line, a pin's too, is where it is in
  the ruler's numbers (`models.sequence.where`, by Seq\*'s `LensOptions.where`: "C 11–41", the chain as the strip is
  named, or "A 104–134" by the author's; the first and last residues modeled in the window). Why: it stands over the
  ruler, and a range is read off it. The ruler is the band's. An extension's track says its own words (Tracks, `cell`).
  A click and a double click in a lens are the plugin's as in the band (`clicks.ts`); Seq\*'s `lens.close` key is
  unbound, so Escape closes only a pin with the focus in it and is otherwise the plugin's (`focus.escape`).
- **Numbers**: a chain whose author's numbers are not its places in the sequence has them on its unit, a Seq\* numbering
  `author` (`segments`: runs that count on by one, so a gap, a jump, a negative start and an insertion code are as the
  file has them; a residue not modeled has none), so what Seq\* says of a residue to a screen reader names both ("A 43
  (author 136)"). **What the ruler counts by** is a setting (`sequence.set-numbering { numbering }`,
  `plugin.models.sequence.numbering`): `label`, the place in the sequence as the file gives it, or `auth`, the author's
  (Seq\*'s `setRulerNumbering`): the band's ruler, its text's numbers, every lens's ruler, a lens's line and the ranges
  of helices and strands follow at once. It starts as the composition's `config.sequence.numbering` (`label`); the
  view's, as the lens is: never saved, no step. By the author's, a chain numbered alike has the same ruler, a residue
  not modeled has no number (a tail of them: Seq\*'s "not numbered by author"), an insertion code no tick. A
  SeqViewSpec's rulers count as it says: the lens's line (Seq\*'s own) and the ranges of helices and strands
  (`shownNumberAt`) follow the ruler it shows, and the command says the setting is a structure's sequence's. Why
  `label`: the file's numbers have no gap and no jump, so a ruler reads as one. **A typed range reads
  `config.targets.numbering`**, whatever the ruler shows, and says so where they differ (Targets › Resolution,
  Numbering). Why: an address means one thing in a script, a link and a field.
- **Tracks** (`sequenceTracks` on a feature or an extension, read once at creation, as `labels`; `bandTracks`): the band
  can show the built-ins (`ruler`, `letters`, `secondary`), then each composed part's tracks in the composed order
  (`plugin.models.sequence.tracks`; `sequence.add-track` and `set-tracks` accept them), each under its label. A track's
  id is a Seq\* id (`<owner>_<name>` or `<owner>.<name>`: letters, digits, `_`, `.`, `+`, `-`). What a provider gives
  (each asked with `{ structure, data, models }`, but `cell` and `auto`):
  - `layer`: the Seq\* layer it draws, asked once a description; `undefined`: nothing to draw now. Its data is one
    function of a residue: `values(at)` (a number; none: a gap) or `ranges(at)` (a category; consecutive residues of one
    are one range), `at` the residue's first atom, reused. The band asks it for each residue of each chain shown (a
    chain's copies once, unless it reads positions) and describes a Seq\* node a chain, the layer drawn over it; with
    neither, the layer is Seq\*'s own (`{ type: 'ruler' }`). A track whose residues have none has no row. Why a function
    and not lists: a layer names its data by address, which only the description holds; the chains of one entity differ
    (a predicted multimer's scores); and the cell asks the same function. A `domain` is given: each chain's layer has
    its own else.
  - `cell(reading, at)`: what it says at a residue (Seq\*'s `TrackCell`), in the lens, a pin and the band's hover card,
    with no wiring in the viewer (`models.sequence.cells`); `at` none where no residue is modeled; without it, the value
    as Seq\* reads it. **One function a quantity**: the cell and the 3D label call it. Why: "92.3" beside "92.30" reads
    as two scores.
  - `applies`: true, or why not. `models.sequence.tracksOf(structure)` (a menu's and the inspector's list) has the
    tracks that apply and those shown; `add-track` of another is refused with the reason
    (`struct.properties.not-applicable`). Why: NtC classes under "Add track" for a protein.
  - `prepare({ …, assets, signal })`: a promise while there is something to read (a report fetched), else `undefined`.
    `signal`: the command it is read for was stopped; the command then ends at once and adds nothing, whatever the read
    does. `sequence.add-track` reads it first through the run's assets: a failure fails the command, the band unchanged.
    A band that has the track already (a session's, `set-tracks`) reads it when described, and is described again; a
    failure is the track's (below). `trackProperty` (`/extension`) is it, and `version`, for a model property: read as a
    theme's is (model › Properties, `attachToModels`, `isToAttach`: a file without one fails it only alone), once
    whichever tracks of whichever structures of the same models ask, referenced so its hover line is said too.
  - `version`: what the picture was made from beside the models, compared at each engine update; changed, the band is
    described again (another charge set, the membrane hidden). Of the values of **every** model of the structure
    (`trackProperty`'s): by the first's alone, a set of another's left its bars as they were. The model is the band's to
    follow, never a provider's to say. Why: a provider without a version kept the last model's bars.
  - `readsPositions`: it reads where the atoms are (ANVIL's membrane): asked for each copy of a chain, not once for them
    all. A row that stands for its copies (`CollapsedCopies`) draws what they all have; where they differ, nothing, its
    cell "Differs, by copy". Positions are the structure node's own, so a move of the whole changes nothing.
  - `auto(data)`: in a structure's band while none is set. Only where the data is in the file and is what the structure
    is read by (the confidence of a prediction): the start shows no more than that.
  - Colors from the 3D theme's own numbers: `binnedColor`, `continuousColor`, `categoryColor` (`/extension`).

  A lazy extension's tracks are its stub's (`stub.sequenceTracks`: id, label, `auto`, `applies`), listed from creation;
  the rest is the loaded part's once it is in. `sequence.add-track` and `set-tracks` naming one load the part first (a
  failed load fails the command, the band unchanged). One a band draws before the part is in (a default track, a
  session's band) loads the part, then the band is described again: not a failure. Why: a band shows a track without the
  extension in the start bundle. Until then, and while a track's data is read, its row stands empty (`EmptyRowPx`: 32
  px, a row of values), as a built-in track's does with nothing to draw (20 px, the row's own): what is below the band
  does not move as it comes. One that throws, whose data cannot be read, or that no part provides (a session from
  another composition) is left out and said once for its structure and model until it draws
  (`struct.sequence.track-failed`, a warning; EC-123), its Log entry with Retry (a command run again, as a failed
  run's): `sequence.add-track` of a track the band has and left out reads and draws it again, no step; it fails with the
  reason. The band and its other tracks are kept. **Left out**: `models.sequence.leftOut` lists those of the band now
  (structure, track, its first issue) until each draws or is taken out; a viewer says them beside the band. Reads are
  kept by the same three (`trackKey`). Why: a report one entry lacks said nothing of the next entry's.

- **Following** (`track-runtime.ts`): the band keeps the structure its tracks were drawn from. Another model or frame
  (another assembly, for a track that reads positions) is described once no frame came for 100 ms and nothing plays that
  structure's frames; read first where the provider reads (`prepare`). A settle waits for it, not for the end of the
  playing. Why: a description a frame would hold back the playing. **Until then a track says what it draws**: its cell
  reads the structure it was drawn from and names its frame ("92.3, very high · frame 3"), "updating" where the models
  are the same. Why: the shown frame's words over another frame's bars said two things at once. The hover label is
  always the shown frame's. A show whose viewer opens while the model changes compares again at its end; a step's saved
  description comes back with what its tracks were drawn from. The picture before stays until all that the next reads is
  in. A track that draws the same for another model (`sameFor`, built in only: the file's secondary structure, one for
  its models) follows nothing. Other chains or copies (another assembly) are described at once.
- **Edits** (`edits.ts`, `description.ts`): what a person changed in Seq\* (a track hidden, moved, sized, colored, a
  label, a mark) is put on each description of its structure: another model or assembly, a track added, another
  structure shown in between, the file loaded again.
  - **Showing a band never changes the edits.** Only a command on that structure's band does: a person's edit in it, or
    one of the band's commands that says otherwise (`editsLeft`: a track taken from the band ends the edits in it, a new
    order of the tracks the moves, `sequence.set-colors` the letters' color). An edit that does not apply to what is
    shown (no such track in this structure, this assembly, this extension's state, or a value the description now says
    otherwise) is kept, left out, and tried again at each show. Why: a show is no decision of a person's; one that
    pruned lost edits with every copy, late extension or assembly nobody had thought of.
  - **The edits are the structure's in the scene** (`EditsKept.own`: by ref and identity, a ref can hold another entry).
    Its identity, the entry and its sequences (`identityOf`), only says what a structure without edits of its own
    **starts from** (`starts`: the list changed last): loaded again, a second copy, a session. Two copies start alike,
    then go their own ways: a change of one first gives the others what they had. The starts of the 64 identities
    changed last are kept; a structure in the scene keeps its own whatever their number.
  - **An edit is plain data** (`BandEdit`: repr's op told from the description as the plugin made it, by the nodes'
    ids). It applies where the description still says what the edit changed (`was`, `order`). A moved track goes after
    the nearest of its neighbours that is there; an added track is where the band's order has it, last. An edit nobody
    touched stays as it was made when another is (its neighbours may be tracks not there now).
  - **An edit that names a chain is of that chain under that operator** (`units`: `u<i>` is a place), compared by the
    operator's matrix less the whole structure's move. Why: each assembly names its first copy `ASM_1`. A chain is named
    by an address (the edit's path, what it writes, its layer's data), never by words: a label may read "u1".
  - **With `sequence-bands`**: the level holds them beside the bands, so a step puts back the edits of a structure not
    shown (it shows them when it is next shown), and a session keeps them with each structure's band (`edits`: what they
    were made on and the list, empty for a copy with none beside one with some; `start`, with one structure of an entry:
    the entry's start, `true` for that structure's own list). An open replaces them all; a band without them has none
    (an older session's).
  - The document changes in place while the structure is the one shown (Seq\*'s `viewer.update`: the zoom, the view's
    history and the legends stay), its link kept while the complex is the same.

- **Kinds** (`SequenceBand.kinds`, `bandKinds`): the non-polymer kinds the band shows, each on or off: `ligands`,
  `ions`, `water`, `sugars` (`BandKinds`). A new structure's band shows the ligands (`DefaultKinds`), the others off.
  Why: what binds is what a sequence is read beside (the author, 2026-12-02: "showing ligands in the sequence bar");
  hundreds of waters and ions say nothing on an axis, a click away. A band without `kinds` (an older session's or
  step's) shows none, `everything: true` every kind; the next kinds change writes `kinds` and drops `everything`. Why:
  an older session keeps the look it was saved with. A shown kind's units are described as Seq\* molecules (`class`
  `ligand`, `ion` for single-atom residues, `water`, `branched`: its residues the unit's component codes in order), a
  unit each (its chain, its author chain, its operator where the chain has copies), a chip, shown in the complex's
  section after the polymers in Seq\*'s class order (`branched`, `ligand`, `ion`, `water`). **They follow the chains
  shown**: a unit shows while a polymer chain of its author chain shows; a unit of an author chain with no polymer
  (water of no chain) while any chain does; chains None, none. **Copies collapse as a chain's do**: a chip's chain of
  `CollapsedCopies` copies or more is one chip, its first copy's, naming no operator (the link joins every copy: its
  hover and selection reach them all), its count after its label (`HEM ×60`). **Its label**: its component where its
  residues are one (`REA`), with its chain where that component is on more than one chip of the band (`ZN · F`), else
  its chain. Why: three `ZN` side by side cannot be told apart, one `REA` needs no chain. Every chain apart, a chain's
  chips (its author chain's) follow it in its section, the rest a last section (`others`).
  `sequence.set-kinds { structure?, kinds }` (a `commit`, one step; the list in `BandKinds`' order, duplicates dropped;
  the kinds read already: no step; an unknown kind or a non-list: `invalid`). Why a list and not a kind and its switch:
  one shape with `set-tracks`, and a menu's toggle is the list with or without its kind. v5's Everything is
  `sequence.set-everything { structure?, on }`: every kind on, or none (v5's Polymers), written as `kinds`. Linked as a
  polymer is (`describe.ts`): a molecule's position is its unit's residue in order, so hovering or selecting its chip
  lights its atoms and the atoms' residue is its chip. Why a band option and not a mode: the chains shown, apart and
  tracks are the polymers' and stay; v5's Chain and Polymers are `set-chains`. A chip per heavy atom (Seq\*'s `atoms`
  form) and the contacts' arcs are not built (`packages/struct/TODO.md`).
- **Not built**: track order and visibility apart from removal, ensembles (`config.sequence.ensemble`),
  `config.sequence.maxChains` and `keysOnConflict`, Seq\*'s commands under `sequence.*`, the `sequences` session level's
  save and open (the `sequence-bands` level is saved and opened, with `sequences`: the bands of the structures loaded).

## Volumes

The `volume` feature (`src/features/volume/`, in the default composition, not the minimal one): the engine's map readers
(CCP4/MRC, DSN6, Cube, DX, density-server CIF), the volume representations (isosurface, direct volume, slice, dots,
segments) and their themes, and the volume and streaming transforms, registered by `init` from the feature's own import
(`engine.ts`); the runs from a chunk, at the first run. Why: the minimal composition carries none of it. The readers'
and volume transforms' definitions are the feature's `session.transformers` (plugin › Session › Data), so a session
holding a map opens again; their parsers come with them into the feature's eager part (+26 kB gzip on the default
composition), a lazy session language being a TODO.

- **`data.load-volume`**: `isoLevel` is `{ value, unit }`, a bare number refused (`struct.volume.iso-level`: σ and the
  map's own numbers differ by orders); exactly one source (EC-244): `{ source, id }` (`config.data.volume.sources`:
  `xray`, `emdb`; an unknown source is `struct.data.unknown-source`), `url`, `file` or `data`; one step, the load's
  result and `loaded`. Each volume of the file (or `entry`'s, the others' cells gone in the step) gets an isosurface at
  `isoLevel` (default `config.data.volume.isoLevel`, 1.5 σ; `unit: 'sigma'` is relative to the map's sigma). A file or
  data past `config.data.volume.maxBytes` (data's size counted before decoding: UTF-8 bytes, base64's decoded length) is
  refused before it is read, and a URL's read is bounded by it (it stops there): `struct.volume.too-large` (EC-352);
  `mode: 'whole'` reads it anyway. A format that is not a map is `struct.volume.not-a-volume`.
- **Any load of a map goes there**: `data.load-url`, `load-data`, `load-files` route a format of category `volume` to
  `data.load-volume` (its source and format passed, in the load's group) when the feature is composed. Why: one level
  and one bound for every way a map arrives.
- **One node per map**: the map cell (`VolumeFrom…`) is the `volume` node; its decorators (custom properties, a
  transform, a color volume, instances) are plumbing, the representations hang from the last one (`NodeDecorators`,
  `tipOf`). Removing a map removes the data and parse cells it alone hangs from (`ownChain`).
- **Commands**: `volume.add-representation` (`{ volume, type, params? }`: `isosurface`, `direct-volume`, `slice`,
  `dots`, `segments`; `params` the type's, `colorTheme` and `sizeTheme` as `{ name, params? }`; returns its ref),
  `set-representation` (a type change keeps the params both types have and the themes; the transfer function is the
  direct volume's params; `{ path, value }` sets one param as `representation.update` does, an inspector's form, a
  type's name resetting its params; coalesced: a drag is one step), `set-isovalue` (a map: each of its representations
  that has a level; or one representation; coalesced by id), `set-visibility`, `remove`, `color-from`
  (`{ ref, source }`: the representations' color theme `external-volume` over `source` by ref, `null` back to `uniform`;
  itself is `struct.volume.color-self`), `transform` (a `VolumeTransform` decorator, a column-major `Mat4` as 16
  numbers; else `struct.volume.bad-matrix`; a volume under a structure or model, the density streamed for it, is
  `struct.volume.streamed`: it is the structure's to move), `list` (read), `get-streaming` (read, below). Each is
  desired state: the same write twice is `changed: false` (EC-9).
- **`plugin.models.volumes`**: each map node with its statistics (min, max, mean, sigma), its histogram
  (`config.volume.histogramBins` bins over min to max, computed once per map object), its grid's samples and voxel size
  (Å, the first axis), its representations and their summaries (`levels`: the engine's type, the iso level in map units
  and whether it was set in σ, the uniform color, the eye); read again only when an engine update touches a volume's
  cells. Why the summaries: a Scene row shows a representation's type, level and color without reading its node. The
  summaries' code (`summaries.ts`, the engine's grid types) comes with the engine's entries (`engine.ts`).

### Streaming

`volume.set-streaming`
(`{ structure, on?, view?, radius?, detail?, box?, dynamicDetail?, selectionDetail?, channels?, retry? }`, a commit)
runs the engine's density streaming on a structure: off removes its streaming cells; on makes them
(`InitVolumeStreaming`, the server `config.volume.streaming.server`; none is `struct.volume.no-server`) when the engine
judges the structure has a map (`struct.volume.no-density` otherwise), then sets the behavior's view (`auto`,
`selection`: around the focus, `camera-target`, `cell`, `box`: v5's static box, `box`'s corners, the structure's bounds
by default; corners given make the view `box`, bad ones (a zero size, `null`) `struct.volume.bad-box`, with another view
`struct.volume.box-view`), radius (Å around a selection; around the camera v5's fraction of the field of view, 0.5),
detail, v5's view params (`dynamicDetail`: around the camera the least detail inside, 0; `selectionDetail`: `auto`'s
around a selection, 6 at most the server's) and the channels (by the engine's names: a level in σ, v5's color, opacity
and wireframe) and their eyes. A view switched to starts from the engine's own defaults
(`VolumeStreaming.createEntryParams`), the selection's radius `config.volume.streaming.radius`. A header that fails is
`struct.volume.stream-failed`, nothing half-built; `retry: true` makes the cells again.

- **Nodes**: the streaming's info cell is its structure's `density` node in the structure's Other group, each channel's
  visual a `density-channel` node under it (`2Fo-Fc`, `Fo-Fc(+ve)`, `Fo-Fc(−ve)`, `EM`), the behavior cell between them
  plumbing; the kinds are registered by the feature's `init` on the scene model: neither the minimal composition nor the
  app's start carries them.
- **`volume.get-streaming { structure }`** (a read) is what the Density row and its form show: `offered` (the engine's
  judgement `set-streaming` uses: one model and an entry id, EC-119), on or off, `state` (`off`, `waiting` for its first
  data, `on`, `failed` with its message), the entry's kind and id, the server, the view, radius and detail (a box's
  corners, the camera's dynamic detail, `auto`'s selection detail), the server's detail levels' words, and each channel
  (its node, eye, level in σ, color, opacity, wireframe, the header's statistics of its values for a histogram's axis,
  and the histogram of the region read now: `config.volume.histogramBins` bins over the header's range, computed once a
  region, none before the first). A region is read for a new view, box, radius or detail only: a level, color or eye
  edit updates the behavior cell, whose query is answered by the engine's cache (25 entries) for the same box and
  detail, the visuals made again locally. It returns `plugin.models.density`'s value (committed ⊕ pending, Models ›
  Overlay). A structure gone while the command's code loaded reads as off, no error (a page that clears the scene right
  after a load).
- **`volume.boxify-streaming { structure }`** (a commit; v5's Boxify): the box the around-the-focus view holds now
  (`selection`), grown by its radius, becomes the view `box` (`get-streaming`'s `view`): the density stays where it is
  while the focus moves. Refused, `struct.volume.not-boxable`, when the density is not streamed, is not around the focus
  or the focus has made no box yet. Why a command of its own: `view` names the engine's regions that follow something; a
  box is a place, made from the one it replaces.
- **Beside the lane**: a turn-on reads the entry and its header before the lane (`before`), makes its cells at once with
  no region (`state: 'waiting'`, `reading: true` while it is on its way), and the region is read after the lane; the
  command answers when it is there, other edits run meanwhile. Every region of a stream a command made or changed is
  read so (`VolumeStreaming.Behavior.readsBeside`): the one before stays drawn until it. The engine's own
  `InitVolumeStreaming`, a session's and a document's stream read inside the state's update, as in 5.x. Why: a state
  update that waits for a server holds every other edit behind it, and a press must show at once.
  - One region at a time: another asked for (a box, a focus, another view) ends the read of the one before. The camera's
    next one waits for it instead, and what is read is drawn: with each move ending the read, a camera that keeps moving
    over a slow server would draw nothing until it rests. A region not there in 60 s fails, so a server that never
    answers holds up no other. What a read writes is its node's box alone, over the params as they are then, and only
    while they still ask for it: a level set meanwhile stays, as does a newer focus's box.
  - A run in a group or another run has the lane: it waits for its region there. An edit of a channel waits for none.
  - A region that fails fails the command that asked for it (`struct.volume.stream-failed`); its step stays. With none
    drawn the stream is `failed`; else it is `on`, the region before stays drawn, and `message` says so. `retry: true`
    reads the region again (as does asking for it), the levels and the view kept; cells that failed are made again.
  - A hidden stream (itself or a node above) stops its read, and reads once shown; the waiting command answers.
  - Undo, off or the structure's removal takes the cells and stops the read; the waiting command answers.
  - Stopped by its signal, the command takes back what it did: its step undone while it is the last one, else the stream
    turned off. Why: a half-built stream is neither on nor off.
  - A redo makes such a stream again beside the lane too, its header known. A session or a story step reads both in the
    state's update, as its cells are said anew.
- **`plugin.models.density`** (`DensityStreams`, `features/volume/density.ts`): each structure's streaming as
  `get-streaming` reads it, committed by every `get-streaming` and at the end of every `set-streaming` (read again after
  an engine change outside a run: Undo), an equal read keeping the value as it was. `edit(structure, channel, field)` a
  channel field's transaction (`on`, `level`, `color`, `opacity`, `wireframe`), sent as `set-streaming { channels }`
  with its gesture (`set-streaming` coalesces: a drag is one step); a level re-makes its visual, so it is sent once at
  the release (`live: false`), the rest live; `editSpec` what it begins, for `transactions.field` (a color button).
  `committed(structure)` the engine's.
- **`plugin.models.densityRegions`**: by structure, a count of the regions its stream has read, moving as each arrives
  (a new data object on the stream's behavior: a level, color or eye edit keeps its data and counts none), its entry
  gone with the stream. Why: a new region changes no node (the cells keep their objects), so a view that shows the
  region's histogram reads `get-streaming` again on it.

- **Reads through the read policy**: the engine's own `fetch` (the server's header, the EMDB and PDBe APIs) is answered
  by its asset manager in every composition (the security feature's `routeEngineFetch`, plugin › Security › Policy), so
  the policy judges it as any read; the data queries are the engine's `managers.asset` reads already.
- **A stream reads as the origin that set it up**: the run that turned it on binds its entries' locations on the server
  to its origin (`bindScope`, by the stream's info cell: off, an undo or its structure removed unbinds them; the same
  cell back, by a redo or a story step listed with it, binds them again before it reads; a file that says a cell under
  its ref, the stream on or off, reads as the file), so a later query (a focus, the camera, a query firing during
  another run, a link's) is judged as that origin, never as whichever run holds the lane. A person's grant covers the
  person's stream; a stream set up by a `url` origin cannot read past that origin's grant. Its headers and regions are
  on its cells' record (Security › Reads again), so who may not read them may not take what they made. One nobody set up
  (a session's) reads a region a run asks for as that run. Why: a run's origin travels with the run, never the lane's
  (Security).
- **Around the camera, headless**: the `camera-target` view reads the camera model of the main view
  (`plugin.models.camera`, pending with no view; the frame's aspect the view's size, else `config.camera.headlessSize`),
  given to the engine's behavior (`VolumeStreaming.setCamera`, from the feature's `engine.ts`), never the canvas:
  streaming needs no view. Without the camera feature the engine reads its canvas (Mol\* 5.x); no canvas either streams
  the whole cell. Why: the model is the camera's one owner (plugin › Canvas › Camera), and a headless plugin streams as
  a viewer does.
- **A stream that goes drops its queue**: the engine's behavior, unregistered or disposed, drops its queued query,
  aborts the read in flight and releases its `streaming` pending work at once; a job already past the queue updates
  nothing, and a read that ended first is neither parsed nor cached. Off, an undo or its structure removed reach it at
  once, as its reads hold no state update (a stream that reads in the update, a session's until a command changes it:
  once that read ends). The plugin's dispose does not unregister the data tree's behaviors: the stream's read scopes end
  its reads.
- **Settle**: a run that changes the view waits for its data (the old density kept until the new one arrives); the
  behavior's own queries (a focus, the camera) are `streaming` pending work until the last queued has run. Tests hold a
  fixture read and see `settle` wait for it.

## Effects

The `effects` feature (`src/features/effects/`, in the default composition): v5's structure effects that had no state
action, as commands of one step each (their runs a chunk, `run.ts`; their transformers listed for the session).

- **`structure.explode { target?, t? }`** and **`structure.unwind { target?, t? }`**: each representation of the
  target's structures (default the current ones) gets v5's `explode-structure-representation-3d` or
  `unwind-structure-assembly-representation-3d` cell (`t` 0 to 1, default 1; a transformer's own default is 0, the start
  of its animation); the same again changes nothing, `t: 0` takes the cell away. No representation is
  `struct.effects.no-representation`, except taking the effect off (`t: 0`, all strengths 1), which is unchanged.
- **`structure.theme-strength { target?, overpaint?, transparency?, emissive?, substance?, wiggle? }`**: v5's
  `theme-strength-representation-3d` per representation, each strength 0 to 1 (default 1, v5's); a kind not given keeps
  its strength, all 1 takes the cell away.
- **`structure.bounding-box { target?, on?, radius?, color? }`**: v5's `structure-bounding-box-3d` under the structure
  (under its conformation transform, so a moved structure's box moves with it), a shape in the scene (radius 0.05, color
  red, v5's); `on: false` removes it.
- Their cells carry the tag `effect:<name>`: the animations' own (`animate-*`, plugin › Canvas › Animation) are another
  place, so a played animation never takes a set effect away. Why: undo restores exactly what was set.
- An effect is its representations' cells at the time it is set: a representation added later does not carry it (v5's
  transformers hang from a cell as these do); set it again.

## Particles

The `particles` feature (`src/features/particles/`, in the default composition, not the minimal one): the engine's
opt-in particles registry (the particle formats of the Loading section, the four representations and their themes, the
list and tile transforms, the frames' animation), at its first use; the runs from a chunk. A list loads like any file
through `data.load-*`.

- **Loaded at first use**: the start has the commands, the model, the scene's rows, and the formats by their
  declarations (the engine's `ParticleFormatDeclarations`, `lazyDataFormat`: names, extensions, what tells one from its
  first bytes), so the list of formats is whole and in its order, a CellPack mmCIF is told from any other, and a plain
  mmCIF or a PDB file never asks for more. What reads and draws a list is a chunk (`engine.ts`, a `lazyEnginePart`,
  plugin › Engine › Lazy parts), registered once per plugin by the first that needs it: a particle format's `parse`, a
  run but `list`, a session with a kind nothing else makes (`session.late`). The load waits inside the run that asked,
  so its task has the action's name from the start; a stop or a disposal meanwhile changes nothing; a failure is
  `struct.data.chunk-failed`, tried again by the next use. Why: 212 kB gzipped that most pages never use. Before that
  the engine's particle representation, action and animation registries are empty. A snapshot with particles set through
  the engine (`engine.state.setSnapshot`) is a use too: the engine asks what is missing first (`snapshotParts`). A data
  tree set alone (`engine.state.data.setSnapshot`) is not, nor is a read of the registries: a host that does it earlier
  registers `ParticlesRegistry` itself, without `ParticleFormats` (a second reader under a declared name is refused; one
  the engine was made with is kept).
- **The source form**: a load's `params` are the format's read params, written on the list's cell before anything draws
  it; `particles.set-source` (`{ ref, params }`) writes them again on the reader's cell (a list's own, or its
  trajectory's for a list of frames): the list is read in place, its node, representations and eye kept.
- **One node per list**: the reader's list cell is the `particles` node; its decorators (targets, a transform) are
  plumbing; its representations are `particles-representation` nodes, its cell (`ParticleListUnitcell3D`) a
  `particles-cell` node under it while drawn (a list without a box gets the engine's `Null`: no node). Its data, parse
  and trajectory cells are hidden.
- **Commands**: `add-representation` (`{ list, type, params? }`: `spacefill`, `orientation`, `fibers`, `target`),
  `set-representation` (a type change keeps what carries over; `params` hold `colorTheme`, `sizeTheme`; or one param by
  `{ path, value }`, as `representation.update`, a drag's runs coalesced: an inspector's form), `set-targets` (Targets,
  below), `read-list` (a read: the source form's params and definition on the reader's cell, the tiles' and the
  playback's values: what the list's inspector edits), `set-source`, `set-frame`, `play`, `stop`, `set-options`
  (viewing), `set-unit-cell` (`{ ref, visible?, color?, opacity? }`: made when shown and the list has a cell),
  `set-tiles` (a list read by tiles: `follow`, `budget`, `maxParticles`, `occlusion` on its tiles views; else
  `struct.particles.no-tiles`), `stream-tiles` (transient, unrecorded), `focus` (`{ ref, particle? }`: `camera.set` on
  the list's bounding sphere or one particle, `config.particles.focusRadius` around it; past the list
  `struct.particles.no-particle`), `transform`, `reset-transform` (a `TransformParticleList` decorator),
  `set-visibility`, `remove`, `list` (read).
- **Frames** (a list read from a trajectory: Simularium): the list cell's frame, written with one update in flight, the
  latest asked winning (EC-111); viewing, never an undo step (`replacesData`). A list without frames is
  `struct.particles.no-frames`, a frame past them `struct.particles.no-frame`. Playback on the clock port as a
  trajectory's (`config.particles.playback`), skipping a tick while a lane run or group is open; playing a list stops a
  structure's playback (one player at a time).
- **A list's targets** (F-PART-2): `particles.set-targets { ref, targets: [{ target, source }] }`, each target by its id
  or its name (a target without one by its id as text; else `struct.scene.not-found`), its source a PDB entry
  (`{ pdb }`: read from the PDB's source `config.data` reads, `config.data.providers.pdb`; an id that would change its
  URL `struct.data.bad-id`, one the PDB lacks a failed target), a URL (`{ url, format? }`: asked of the read policy
  before anything is read, as a load's, refused with its code and reason; a PDB entry's URL too) or a file
  (`{ file: { name, bytes }, format? }`, its size bound by `config.security.bounds.dataFileBytes`), or `null` for the
  format's own; one step, on the engine's targets decorator (`ParticleListWithTargets`: made, updated, removed when none
  is left), so the node, its representations and its eye stay. A target now drawn on a list that draws none gets a
  Target representation, its spheres then drawing the rest (`excludeTargets`). Refused for a list read by tiles
  (`struct.particles.targets-blocked`: its pack's, EC-374). A source not read leaves the list `ok` and that target
  `failed` with its issue (`struct.data.load-failed`, its URL redacted: a warning `models.particles` says once each time
  the target turns failed, by a run, an undo or a session alike): the engine skips a source it cannot read, so the
  target keeps the format's object or none, and its particles stay spheres (EC-373). Why a decorator: a target is a fact
  of the list, never a node.
- **`plugin.models.particles`**: each list's facts (the format, the count in the shown frame, orientations, fibers,
  entities, compartments, the attributes with the list's own ranges, its cell), its targets (id, name; the source:
  `format` with nothing given, else the given file's name, PDB id (read back from the decorator's URL by the PDB
  source's template, so a session names it again) or URL; the state: `none`, `loading` while the decorator reads, `ok`,
  `failed` with its `error`), its representations with their type, color theme in words and uniform color
  (`representationInfo`), its frames and playing state; facts computed once per list object, no pass over the particles;
  read again only when an engine update touches a list's cells.
- **Tiles follow the camera**: `particles.behavior.tiles-follow-camera` (plugin › Behaviors › Default behaviors) runs
  `particles.stream-tiles` on each change of the default view's camera model (mirrored at most once a frame) while
  `models.particles` holds a tiled list (`tiled`), one in flight; with none a move runs nothing (no run, no chunk, no
  allocation: `tiles.quick.ts`); a pass steps each following tiles view the engine judges behind the camera
  (`isParticleTilesViewBehind`).
- **Reads**: a list's file is read whole through the asset manager (the read policy); a particle pack is not read by
  range from a URL (the engine's range reads fetch directly: not offered until they move onto the manager).
