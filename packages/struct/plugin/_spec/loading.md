# Struct\* plugin: loading and data

Part of the specification indexed in [README.md](README.md).

## Loading

Every load is a command of the `data-loads` feature (`src/load/`, `src/features/data-loads/`): `data.load-entry`,
`load-url`, `load-data`, `load-files`, `load-trajectory`, `download` (v5's `Download` transformer at the tree's root:
the data node only, nothing parsed), `run-action` (an engine action of the tree's root, by id or name). Why: the UI, a
host and a link load by one path, with one undo step and one result.

- **One step**: a load is a `commit` run whose work is a group joined by its own signal, so what it composes (a
  representation preset, a session, a MolViewSpec) is the same step; a failure restores the checkpoint, nothing
  half-built (EC-51). What a load runs (`load/runs.ts`, `pipeline.ts`, `files.ts`) is loaded at the first load.
- **Exactly one source** (EC-244): `ids`, `url`, `data`, `files`, a trajectory part's `url` or `file`; none or two is
  `invalid`, `struct.data.source`, naming the field. The typed args say so too (a `TrajectorySource` is a URL or a
  file).
- **Every read through the read policy with the run's origin**: a URL is judged by the run's origin before it is read (a
  refusal is the load's result with its code), then read by the engine's manager in the lane run's scope. Redirects fail
  closed (the policy's `error`) until the network port judges each hop.
- **The result** (`LoadResult`): `made` (the new scene nodes by kind), `structures`, `skipped` (an entry or URL loaded
  already, EC-50: said, nothing loads, no step, unless `copy: true`), `issues` (a partial success says the count and the
  first). `data.load-files` adds `opened` (what each file became).
- **Structures**: the hierarchy the loads build (`default`: the first assembly, else the model; `model`; `all-models`,
  or `models: 'structures'`, a structure per model, F-TRAJ-5), or an extension's hierarchy preset (**Hierarchy**: a
  catalog preset of `kind: 'hierarchy'` with a `command`, run in the load's group with `{ trajectory, params, visuals }`
  and answering `{ structures }`, their look its own; listed in the loads' Hierarchy choice by its title: wwPDB's
  Chemical Component); another is `struct.data.no-hierarchy`. **v5's properties nodes** in every hierarchy, the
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
  `{id_lower}`, `{id_hash}` (the PDB's divided folder) and a load's values (`{detail}`). The server is `provider`, else
  `config.data.providers.pdb` where the source has it, else its first; one the source lacks is
  `struct.data.unknown-provider`, never a fallback. An id is letters, digits, `_`, `.`, `-`, never `..`
  (`struct.data.bad-id`, `field: ids`), checked before and after a source's `idOf`. Why: an id must never change the
  template's path, query or host. Each download is named as v5's (a file's `name` template, PDB-IHM's `labelOf`: "PDBe:
  1tqn (updated cif)", "RCSB PDB: 1tqn (bcif)"). Maps (`config.data.volume.sources`) are v5's `DownloadDensity`'s the
  same way, by v5's ids, in its order, `pdb-xray` the default: PDBe's X-ray maps (`type`: 2Fo-Fc, Fo-Fc), the EMD and
  X-ray density servers (`pdb-emd-ds`, `pdb-xray-ds`: PDBe, RCSB PDB, `detail`), then EMDB's files; the plugin's earlier
  ids (`xray`, `emd-ds`) are accepted (`VolumeSourceAliases`). Why: v5's details as they were (the author's rule).
- **Params** (`features/data-loads/params.ts`): each load's params are v5's action's, flat, with v5's labels,
  descriptions and defaults (a source's example id is the ids' default), following `source` and `provider` (`reshapes`).
  They are the one definition: a form draws them (Home arranges them in v5's shape, viewer › Home), a host's args are
  checked against them. v5's `options`: `type` (the structure type before a model is read: auto, model, symmetry mates,
  symmetry by indices or by assembly; it wins over `assembly`), the representation preset (`preset`), `asTrajectory`
  (every mmCIF entry one trajectory, one blob read; on a source not of mmCIF files each entry loads alone and the result
  says so, `struct.data.no-trajectory`), `visuals` (`false`: no preset, no reader visuals). The type's groups carry v5's
  common params, the bonds the engine's providers' choice, and `symmetry-assembly`'s generators v5's editable list; the
  preset options keep their groups. `data.load-url` is v5's `DownloadFile`: its format the registry's first by default,
  then `zip` (each file of the archive) and `gzip` (the file inflated), both opened by the files dispatcher, `auto` an
  added option; `binary` (v5's `isBinary`) false by default, `auto` added. `data.download` is v5's `Download`: `url`
  (its example the default), `label`, `isBinary` (hidden while `asResponse`), `asResponse` (true), `decompress` (auto);
  it reads through the read policy as any load and makes one data node, no scene node and no `loaded` (its result `ref`;
  the step is a change); a bare data node is not a load of its URL (EC-50). A trajectory's parts (`model`,
  `coordinates`) are v5's `LoadTrajectory`'s: a URL or a file (its picker taking the part's kind's extensions, v5's
  `accept`), a format (v5's first of the part's kind the default, `auto` added), `binary` for a model; `box` is the
  plugin's own, a host's (v5's `LoadTrajectory` has none: v5 gives a trajectory its boxes from an `.xsc` opened after
  it, which `data.load-files` does too). A value a form would not offer (a list of ids, a preset with params, an unknown
  source) widens its param, so the command's own check refuses it with its own code. `testing`'s `v5LoadActionParams`
  gives v5's actions' params over a plugin's engine, for tests that compare field by field.
- **`data.add-trajectory { model, coordinates, label?, preset? }`** (v5's `AddTrajectory`): a model or topology and
  coordinates the tree already has (its form's selects list them by label: what a `data.load-trajectory` or a read of a
  file left), as a trajectory: one step, its first model's structure built as every load builds it (v5's properties
  nodes, Loading › Hierarchy) and the preset. A ref that is neither is the form's own refusal (`invalid`).
- **PDB and GRO** are every loading composition's (the minimal's too): `data-loads`' `init` registers them with the
  engine from a chunk of their own (`load/formats.ts`).
- **Trajectories** (the `trajectory` feature): a model or a topology plus coordinates, periodic boxes optional (NAMD
  `.xsc`), one step. Its readers (PSF, PRMTOP, TOP, DCD, XTC, TRR, NetCDF, LAMMPS, XSC) and the rest of v5's structure
  files (CIF core, PDBQT, PQR, XYZ, LAMMPS data, MOL, SDF, MOL2: PubChem's entries are MOL) come from a chunk of their
  own, registered with the engine by `init`, so the minimal composition carries none. `trajectory.set-frame` (viewing
  that rebuilds the frame's data: `replacesData`), `play`, `stop`, `set-options` (v5's trajectory animation's params,
  flat, its defaults: `mode` `loop`, `palindrome`, `once`; `direction` forward or backward, a loop's or a single pass's,
  a backward one from the last frame down, as a single pass started at its end runs from its own first frame; `timing`
  `fixed`, a pass in `secondsPerPass` (1 to 120 s, v5's), `computed`, a frame each 1/`targetFps`, both skipping the
  frames a late tick missed as v5's phase does, or `sequential`, every frame at most `maxFps`; `playbackOptionParams`),
  `get` (read), `set-periodic` (a commit: whole, box, no jumps, off; no box: `struct.trajectory.no-box`). Playback steps
  on the clock port, outside a command, and skips a tick while a lane run or group is open (its frame would join that
  step); one frame update in flight, the latest asked wins (EC-111); one frame has nothing to play (EC-110).
  `plugin.models.trajectory` says what plays; `plugin.models.frames.of(structure)` each structure's frame
  (`{ frame, frames, periodic? }`, one frame without any; `periodic` when its frames have a box), read again at each
  write of the engine's data while some structure is asked for: what a frame row and the canvas bar show.
- **`loaded`** (plugin › Behaviors › Events) after a load that made something. A load that composes an open (a session,
  a MolViewSpec) leaves out what that open made: the open announced it with its own camera. Why: one event a thing made,
  so frame-on-load and properties-on-load run once.
- **Sizes before reads**: a file's `size` and base64's decoded length are checked against
  `config.security.bounds.dataFileBytes` (1 GB) before anything is read or decoded; detection sniffs a file's first 64
  KiB only; the dispatcher reads one file at a time.
- **`data.run-action`** runs engine actions, which may read around the asset manager: offered to `person` and `host`
  runs only (`struct.data.origin-refused`).
- **The chunk** of the runs is fetched at the first load; a failed fetch is `struct.data.chunk-failed` and is fetched
  again by the next load (`lazyChunk`).
- **Load actions** (`plugin.models.loadActions`, Home's wells): the built-ins whose command is composed (Download
  structure, Open files, Download density, Download file, Load trajectory, Download data (`data.download`), Paste data
  (`data.load-data`)), then the features' `loadActions` in composition order.

### Formats

`plugin.models.formats` (`FormatRegistry`, `load/registry.ts`) lists what the plugin reads now: the engine's readers
(its registry is the truth for them, mirrored), then the composed features' `formats` (the session's `.molsj`, `.molsx`,
`.molj`, `.molx`), then a lazy part's `stub.formats` (`lazy` until the extension host marks them `loaded`, EC-57). A
feature's format of an id the engine also reads is the feature's. The list is read again when the engine's readers
change (a feature's `init`, a runtime).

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
  Snapshots), `firstSnapshot`, `camera` (`keep`, else the document's), `extensions` (`config.mvs.extensions`, on).
- **One step**, in the load's group; `loaded` with the document's camera (`LoadEvent.camera`) unless `camera: 'keep'`. A
  cell the document builds that fails fails the load, `struct.data.load-failed`; a text that is not a MolViewSpec is
  `struct.mvs.invalid` (EC-58).
- **Every read through the read policy with the run's origin**: the document's `url`/`uri` params are asked as the run's
  reads before it runs (a refused one is the load's issue, nothing half-built), then read in the run's narrowed scope.
- **MVSX**: its entries are read as `arcp://<archive>/<path>`. The archive's id is added to the security part's
  `archives` when the plugin opens it; the policy grants `arcp:` for those ids only, any other is `location-refused`.
  Why: an `arcp:` URL is the archive's own reads, never another's or a guess.
- **Names the runtime leaves to the app**: the color themes a document's color nodes name (`molstar_color_theme_name`,
  `names.ts`; under a `volume_representation`, a volume's) are registered through the look before the load (plugin ›
  Themes › On demand); one it cannot register is the load's issue (`struct.mvs.names-missing`) and drawn with the
  default. Why: a name the engine lacks is drawn by the registry's default (a secondary-structure cartoon in chain
  colors).
- **A step's canvas is the runtime's** (its reset to the engine's defaults, then the document's `canvas` node), shown
  through the look model (plugin › Canvas › Look and device): the picture is the document's, as in Mol\*.
- **Parity** (`_test/parity.test.ts`): each step of each example story (`examples/mvs-stories`, offline) draws as on a
  reference engine (`DefaultPluginSpec` and the `MolViewSpec` behavior): each representation's type, params and themes,
  the view's look and the look model's; a difference kept is listed with its reason.

### Opening files

`data.load-files` is the one dispatcher (`load/files.ts`): each file detected by its name, else its first bytes, before
anything loads; then in one step the first session (the others said, `struct.data.sessions-dropped`, EC-56), then the
MolViewSpec files (one load: the later files' steps appended, or only the first, `struct.data.mvs-dropped`), then the
data files, then the SeqViewSpec files (`data.load-svs`, when the `sequence` feature is composed; after the data, so
they link to what the gesture loaded), then the scripts whose format's command is composed (an extension's: the command
language's `script.open`, which puts the script in its console and runs nothing, EC-289). A script whose command is not
composed, or a format whose command is not, is `struct.data.unsupported-file`; an unknown file is an issue and the rest
still load (EC-55); nothing loadable fails as the first unknown did. A session sets the camera itself
(`LoadEvent.camera`).

## Sequence

The `sequence` feature (`src/features/sequence/`, the default spec only): one Seq\* viewer per plugin, made headless at
its first use (`plugin.models.sequence.viewer()`) from a chunk of its own (`runtime.ts`), so a plugin that never shows a
sequence loads none of Seq\*; a UI mounts this viewer. Why headless and in the plugin: the link, the sequence commands
and SeqViewSpec loading work with no UI (a host, a test).

- **Viewer**: the plugin imports `@molstar/seq-viewer/headless` only (Seq\*'s headless entry: the viewer made with no
  target, the ports' types, the structure link, the core's entries a headless spec lists), never its views or its
  default spec (which lists the UI's parts). The composition is the plugin's: the seq runtime and the core's layer
  types; the hover, navigate, select, addressing and editing behaviors; no story (a jump is a cut); its assets read as
  Loading says.
- **The band's structure** (F-SEQ-2): `sequence.show { structure | null }` (`view`, safe) describes a structure to
  Seq\*: each polymer entity a sequence (position `p` is `label_seq_id` `p + 1`; an id the entity lacks an `X`), each
  polymer chain a unit of the complex `/data/structure` (its `label_asym_id`, author chain, operator when the chain has
  copies, observed runs), a view of its letters. `sequence.behavior.follow` (on) runs it for the focused structure and a
  load's first structure. A description is the view's: no step. A structure removed clears the band (`structure` none,
  the description gone); `sequence.show` of a structure not there is refused (`struct.scene.not-found`). The last root
  given wins: a show (or clear) whose sources open after a later root was given (a show, a clear, a SeqViewSpec, a
  restore) sets nothing more. Why: a re-show out of band (a track's extension loaded, the secondary structure computed)
  ended after a later show and took the band back.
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
  (`selection.unobserved: inert`: no hover, no drag paint; nothing was modeled there), what Seq\* selects itself (a
  drag, a key) as `selection.set` (`selection.clear` when it clears), its jumps to a Location as `focus.set`, each run
  as `person`; its Escape unbound but a drag's (`view.keys`: `selection.clear` none), so the key is the plugin's
  (`focus.escape`, plugin › Focus › Escape: the focus goes before the selection there too); into Seq\*: the hover
  model's current hover (not the `sequence` surface's), the selection's atoms of the structure, the focus in it. Echoes
  are the link's to drop (by value, Seq\*'s `linkStructure`); the side filters none, so a selection cleared and made
  again in 3D lights the band. The marks (Interaction › Channels) light the band too: the side's `onChannel` gives the
  union of every owner's marks of a tone in the structure, as Seq\*'s highlight channels `struct-mark-primary` and
  `struct-mark-secondary` (`MarkChannels`), the secondary less the primary (one tone a residue, as in 3D), named by the
  marks' `name` ("Aligned range") in its legend when every mark of the tone carries the same one (owners that differ, or
  a mark with none: the loci are all theirs), else "Marked (primary)" and "Marked (secondary)", each in its tone
  (`CanvasModel.markTones`, the engine's defaults without the canvas feature), sent again when a tone changes. A frame
  rebinds; only a scene change (a structure added or removed) walks the structures again for an unlinked SeqViewSpec.
  Measured at 50,000 residues (20 chains): described in 5.5 ms, the table in 3.3 ms, a hover's lookup 1.3 µs (3D to the
  band) and 0.7 µs (back).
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
  band). An edit during a lane run (a slow load) joins that run's step (plugin › History, the runner's rule): undone
  with it. An agent's turn or a gesture is the run's `gesture` (`sequence.edit` coalesces): one step; the plugin has no
  `agent` origin, so an agent's edit runs as the person's.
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
  one's are not), described only while its track is shown. Rows are computed once a chain's copies (its entity and
  invariant id), a node a unit on it (`ss-u<i>`), the copies sharing their rows. Why on the unit: a node on the molecule
  is every unit's of it, so an element hovered would light every copy (a residue lights one); the collapsed copies above
  keep the nodes few (an assembly of 60 copies is one unit). A structure with no computed assignment yet gets one
  attached (the cartoon's own computation, made once; DSSP where the file has none) and is described again with it when
  it still shows (a settle waits). Why: the band shows what the cartoon draws, and a file without helices and sheets is
  not left blank. Why the complex on one row: Seq\*'s complex layout is the band's point (the author: chains on one
  track as a complex, not a line each). The text view (the `text` and `compact` styles) is one section of the complex,
  its column centred (`align: center`), its lines whole groups of 10 (Seq\*'s default `group`) across the width, one
  numbering (each line's first and each group's end; the band's ruler track left out of it, its ticks would crowd them);
  it has no `height`: the host's room fills it (Seq\*'s `setFillHeight`), and `compact` shows it in Seq\*'s compact
  density (`setTextDensity`), the view's choice as the style is. `plugin.models.sequence.chains(structure)`: its polymer
  chains (`label_asym_id`, author id, entity description), each once in its order, what `set-chains` takes (a
  checklist's rows; cached by the structure's data); `chainsOf(structure)` the same as a state, read again at each write
  of the engine's data (one asked before its data waits for it; a structure gone leaves none held), and `shownChains`
  the shown structure's. The band's commands are the command menu's Sequence group (`sequence`).
  `sequence.set-chains { structure?, chains: 'all' | ids, apart? }` (a chain the structure's polymers lack: `invalid`),
  `sequence.add-track`, `sequence.remove-track`, `sequence.set-tracks { structure?, tracks }` (the tracks in order, one
  step: Show all; an unknown track: `invalid`), `sequence.set-colors { structure?, theme, params? }`: each a `commit`
  (`plugin.models.sequence.bands`, the `sequence-bands` checkpoint level, restored before `sequences` so a description
  made again reads its band), the structure the band shows described again; `structure` defaults to it (none shown and
  none named: `struct.scene.not-found`); a band set for a structure not shown waits for it. `sequence.set-style`
  (`none`, `text`, `tracks`) and `sequence.set-legend { visible }` are the view's (`view`, safe;
  `plugin.models.sequence.style`, `legend`, never saved; the legend off by default): the UI that mounts the viewer draws
  them. A described structure has two views of one description, tracks first and `text` (lines of letters) second, the
  text view one section of the complex whatever `apart` says (one more section, never every chain's again); the style
  shows one (`viewer.view.show`), so a style is never a change of the spec. Why: the spec is the document (the
  `sequences` level); a view's run must not move it. `sequence.follow { on }` is `behavior.set-enabled` of
  `sequence.behavior.follow`. The scheme's name is not checked (Seq\*'s registry is not in the headless entry): an
  unknown one is drawn as Seq\* draws it.
- **Tracks** (`sequenceTracks` on a feature or an eager extension, read once at creation, as `labels`; `bandTracks`):
  the band can show the built-ins (`ruler`, `letters`, `secondary`), then each composed part's tracks in the composed
  order (`plugin.models.sequence.tracks`: id and label; `sequence.add-track` and `set-tracks` accept them). A track's id
  is a Seq\* id (`<owner>_<name>` or `<owner>.<name>`: letters, digits, `_`, `.`, `+`, `-`); its `layer({ structure })`
  is the Seq\* layer it draws, asked once a description (`data`: the structure's, none while it is not loaded); with
  `values` (a list a polymer entity, a value a sequence position) the band describes a Seq\* `values` node on each
  entity's sequence and draws the layer over it. Why: a layer names its data by address, and only the band's description
  holds the sequences' addresses (a layer of a type Seq\* has not draws nothing, silently). A lazy extension's tracks
  are its stub's (`stub.sequenceTracks`: id and label), listed from creation; `sequence.add-track` and `set-tracks`
  naming one load the part first (a failed load fails the command, the band unchanged), and its layer is the loaded
  part's. A provider's `auto(data)` adds its track to a structure's band while none is set (the confidence track for a
  model with a confidence score). A lazy part's track a band draws before the part is in (a default track, a session's
  band) loads the part, then the band is described again: not a failure; a failure is said again after a track drew.
  Why: a band shows a track without the extension in the start bundle. One that throws, or a track in a band no part
  provides (a session from another composition), is left out and said once a track (`struct.sequence.track-failed`, a
  warning; EC-123); the band and its other tracks are kept.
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
segments) and their themes, and the volume and streaming transforms, registered by `init` from a chunk of their own; the
runs from another, at the first run. Why: the minimal composition carries none of it. The readers' and volume
transforms' definitions are the feature's `session.transformers` (plugin › Session › Data), so a session holding a map
opens again; their parsers come with them into the feature's eager part (+26 kB gzip on the default composition), a lazy
session language being a TODO.

- **`data.load-volume`**: exactly one source (EC-244): `{ source, id }` (`config.data.volume.sources`: `xray`, `emdb`;
  an unknown source is `struct.data.unknown-source`), `url`, `file` or `data`; one step, the load's result and `loaded`.
  Each volume of the file (or `entry`'s, the others' cells gone in the step) gets an isosurface at `isoLevel` (default
  `config.data.volume.isoLevel`, 1.5 σ; `unit: 'sigma'` is relative to the map's sigma). A file or data past
  `config.data.volume.maxBytes` (data's size counted before decoding: UTF-8 bytes, base64's decoded length) is refused
  before it is read, and a URL's read is bounded by it (it stops there): `struct.volume.too-large` (EC-352);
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
  summaries' code (`summaries.ts`, the engine's grid types) comes in the engine's chunk at `init`, not in the start.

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
  plumbing; the kinds are registered by the feature's `init`, from a chunk, on the scene model: neither the minimal
  composition nor the app's start carries them.
- **`volume.get-streaming { structure }`** (a read) is what the Density row and its form show: `offered` (the engine's
  judgement `set-streaming` uses: one model and an entry id, EC-119), on or off, `state` (`off`, `waiting` for its first
  data, `on`, `failed` with the info cell's message), the entry's kind and id, the server, the view, radius and detail
  (a box's corners, the camera's dynamic detail, `auto`'s selection detail), the server's detail levels' words, and each
  channel (its node, eye, level in σ, color, opacity, wireframe, the header's statistics of its values for a histogram's
  axis, and the histogram of the region read now: `config.volume.histogramBins` bins over the header's range, computed
  once a region, none before the first). A region is read for a new view, box, radius or detail only: a level, color or
  eye edit updates the behavior cell, whose query is answered by the engine's cache (25 entries) for the same box and
  detail, the visuals made again locally. It returns `plugin.models.density`'s value (committed ⊕ pending, Models ›
  Overlay).
- **`volume.boxify-streaming { structure }`** (a commit; v5's Boxify): the box the around-the-focus view holds now
  (`selection`), grown by its radius, becomes the view `box` (`get-streaming`'s `view`): the density stays where it is
  while the focus moves. Refused, `struct.volume.not-boxable`, when the density is not streamed, is not around the focus
  or the focus has made no box yet. Why a command of its own: `view` names the engine's regions that follow something; a
  box is a place, made from the one it replaces.
- **`plugin.models.density`** (`DensityStreams`, `features/volume/density.ts`): each structure's streaming as
  `get-streaming` reads it, committed by every `get-streaming` and at the end of every `set-streaming` (read again after
  an engine change outside a run: Undo), an equal read keeping the value as it was. `edit(structure, channel, field)` a
  channel field's transaction (`on`, `level`, `color`, `opacity`, `wireframe`), sent as `set-streaming { channels }`
  with its gesture (`set-streaming` coalesces: a drag is one step); a level re-makes its visual, so it is sent once at
  the release (`live: false`), the rest live. `committed(structure)` the engine's.
- **`plugin.models.densityRegions`**: by structure, a count of the regions its stream has read, moving as each arrives
  (a new data object on the stream's behavior: a level, color or eye edit keeps its data and counts none), its entry
  gone with the stream. Why: a new region changes no node (the cells keep their objects), so a view that shows the
  region's histogram reads `get-streaming` again on it.

- **Reads through the read policy**: the engine's own `fetch` (the server's header, the EMDB and PDBe APIs) is answered
  by its asset manager in every composition (the security feature's `routeEngineFetch`, plugin › Security › Policy), so
  the policy judges it as any read; the data queries are the engine's `managers.asset` reads already.
- **A stream reads as the origin that set it up**: the run that turned it on binds its entries' locations on the server
  to its origin (`bindScope`, by the stream's info cell: off, an undo or its structure removed unbinds them, a redo
  binds them again), so a later query (a focus, the camera, a query firing during another run, a link's) is judged as
  that origin, never as whichever run holds the lane. A person's grant covers the person's stream; a stream set up by a
  `url` origin cannot read past that origin's grant. Why: a run's origin travels with the run, never the lane's
  (Security).
- **Around the camera, headless**: the `camera-target` view reads the camera model of the main view
  (`plugin.models.camera`, pending with no view; the frame's aspect the view's size, else `config.camera.headlessSize`),
  given to the engine's behavior (`VolumeStreaming.setCamera`, from the feature's engine chunk), never the canvas:
  streaming needs no view. Without the camera feature the engine reads its canvas (Mol\* 5.x); no canvas either streams
  the whole cell. Why: the model is the camera's one owner (plugin › Canvas › Camera), and a headless plugin streams as
  a viewer does.
- **A stream that goes drops its queue**: the engine's behavior, unregistered or disposed, drops its queued query,
  aborts the read in flight and releases its `streaming` pending work at once; a job already past the queue updates
  nothing, and a read that ended first is neither parsed nor cached. What reaches it: off, an undo or its structure
  removed unregister it only once the engine's state queue gets to the removal, which waits behind a read in flight (the
  read is the state update holding it), so through them the read completes and its queued follower is dropped, never
  aborted; the plugin's dispose does not unregister the data tree's behaviors (the engine's dispose unregisters the
  behavior tree's only): the stream's read scopes end its reads. The abort is reached by a direct `unregister` or
  `dispose` of the behavior. Why: a cancellable state queue would be a third engine change (TODO).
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
list and tile transforms, the frames' animation) registered by `init` from a chunk of its own; the runs from another. A
list loads like any file through `data.load-*`.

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
