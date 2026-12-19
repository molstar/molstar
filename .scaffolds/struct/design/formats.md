# Formats and loading: one load pipeline, every file kind a provider, every load a command

## Intent

A person or a host brings data into the viewer: a database entry, a URL, files picked or dropped, a MolViewSpec, a
SeqViewSpec, a session (new or v5), a script. Every path ends in the same place: a command of the plugin that resolves
the source, picks the format, builds in one commit, and returns a result with what was made and what went wrong. The
plugin does all of it headless; the default UI adds Home's load actions, the drop overlay and the open-files picker over
the same commands. The app (`apps/struct-viewer`) adds URL parameters, which are the app's, not the plugin's.

Features: F-LOAD-1 … F-LOAD-13, F-SESS-3, F-SESS-4, F-URL-1 … F-URL-3, F-SEQ-1, F-EXT-ZENODO-1, F-EXT-G3D-1,
F-EXT-JSONCIF-1, F-EXT-CMDL-3, F-EXT-WWPDB-1. Edge cases: EC-50 … EC-60, EC-140 … EC-148, EC-160 … EC-171, EC-244.

## Precedents

- Mol\*'s data format registry (the engine's built-in format providers: parse, trajectory, volume, shape, topology,
  coordinates): taken whole, through the wrapped engine ([plugin-context.md](plugin-context.md)); not taken, its
  drag-and-drop manager as the dispatcher (the plugin's own dispatch decides, see below).
- The MolViewSpec runtime (`loadMVS`, `loadMVSX`, its format providers and behavior): taken as is, run on the wrapped
  engine; not taken, its drop handler (the plugin's dispatch calls the runtime itself).
- Seq\*'s embedding (`createSeqViewer`, `viewer.load`, `readArchive`, `linkStructure` with a host-written
  `StructureSide`, `hostHistory`): taken; Struct\* writes the adapter, which does not exist yet.
- Seq\*'s archives (an index, a spec and data files in a zip, read over the assets port with limits): taken as the
  shape of the session archive ([session.md](session.md)).

## Decision

### One pipeline

- **Every load is a command** (`data.load-entry`, `data.load-url`, `data.load-data`, `data.load-files`, `data.load-trajectory`, `data.load-volume`,
  `data.load-mvs`, `data.load-svs`, `session.open`; extensions add their own, e.g. `zenodo.load`). The UI never loads by any
  other path. A host calls the same commands (`plugin.commands.run('data.load-url', { url, format })`) or the typed API
  (`plugin.api.data.loadUrl({ … })`), which wraps them.
- **A load is one step**: one commit, one undo step, restoring its checkpoint on failure or abort, nothing half-built
  (EC-51). Several loads from one gesture (a drop of three files) are one step.
- **A load's result** says what it made (the new nodes' refs, the structures by label), what it skipped and why (an
  entry already loaded, EC-50), and its issues (code, message, hint). A result with issues and something made is a
  partial success: a warning with the count and the first issue (F-SESS-5's rule, used by every load).
- **Where a load reports**: in the status line, never in the form it came from (reporting.md): a failure with its hint
  and Retry, a partial success with Show issues, an entry already loaded with "Load a copy" (the same run with
  `copy: true`, EC-50). The form keeps its values.
- **Origins**: each load runs in a command scope carrying its origin (security.md's `person`, `host`, `url`, `file`,
  `link`), and the policy-checking asset manager judges every read the load makes by it (security.md, A3). The UI
  also uses it for the Home rule (F-HOME-3: only a person's load moves the panel).
- **A canvas first**: until the engine change that adds existing representations on attach lands, the viewer attaches
  its canvas before the first load (plugin-context.md, Lifetime); a headless host attaching after a load gets
  `struct.view.attach-after-load` (EC-340).

### The format registry

- `plugin.models.formats` is a reactive list of what the plugin can read now: each format's id, label, category
  (structure, trajectory topology, coordinates, volume, particles, shape, session, MolViewSpec, SeqViewSpec, script), file
  extensions, binary or text, and its owner (built in, or an extension, loaded or lazy). It changes when a lazy
  extension loads; the drop overlay and Home read it live (EC-57).
- The built-in formats are the engine's; an extension adds formats through its plugin part; a lazy extension's stub
  declares the formats it owns, so a file of that kind loads the extension first, then the file (F-LOAD-10, EC-54).
- **Detection**, in order: the format given; the file extension (`.gz` and `.zip` looked through); the content
  (sniffed by each candidate in turn); else a failure listing the known formats (EC-52, EC-55).

### Structures, trajectories, volumes, particles, shapes

- **Structures** open with the hierarchy preset (first assembly, else the model) and a representation preset chosen
  by size (F-LOAD-11); another preset can be named at load and changed later. An entry id goes through the database
  providers the host or the URL chose (F-LOAD-13); several ids in one field load each (EC-53). An entry already
  loaded is said, not loaded again, unless a copy is asked (EC-50).
- **Trajectories**: a topology or model plus a coordinates file (and optionally a box file); one step (F-LOAD-5).
- **Volumes**: with iso levels (absolute or relative to sigma, default 1.5 σ), which volume of a multi-volume file,
  lazy reading of only what the view needs (F-LOAD-6, EC-60). Streaming is `volume.set-streaming` on a structure (the
  density server's view around it), never a mode of `data.load-volume`: a map past `config.data.volume.maxBytes` is
  refused with the hint to stream it or load it whole (`mode: 'auto' | 'whole'`; VOLPART, 2026-11-26).
- **Shapes and others** (kinemage, G3D, JSON-CIF, scripts) are formats of their extensions.
- **Particle lists** are the particles feature's formats (lazy: F-LOAD-10), one list per file (F-PART-1):

  | Format | Extensions | Carries | Its read params (the source form) |
  |---|---|---|---|
  | RELION STAR | `.star` | positions (pixels or Å), Euler angles, class, score | tomograms, micrographs, pixel size (from the file when 0), particle radius |
  | Dynamo TBL | `.tbl` | positions, Euler angles, class, cc | tomograms, pixel size (from the file when 0), particle radius |
  | CryoET Data Portal NDJSON | `.ndjson` | positions, rotation matrices | pixel size (required: the file has no units), record type, particle radius |
  | Artiatomi EM | `.em` | positions, Euler angles, class, cc | tomograms, pixel size, particle radius |
  | Simularium | `.simularium` | frames of agents, fibers, a box | agent types, scale (from the file's units when 0), load geometries |
  | mmCIF assembly (CellPack, PetWorld) | `.cif`, `.bcif` (sniffed before plain mmCIF) | one particle per operator and chain, entities, compartments, fibers | assembly, chains, variant, resolve targets |
  | Particle pack | `.mspk` | quantized positions and orientations, targets, tiles, coarse levels | label; from a URL read by range, tile by tile (F-PART-10) |

  The read params are the format's params (`StructFormat.params`): the load takes them as `params`, and the list's
  inspector shows them as its **source form** after the load (`particles.set-source`, F-PART-7). Every rotation is
  read into one form, so the representations never see a convention. Files dropped together with a list are its
  targets when their names match the list's target names (a STAR with `ribosome.pdb`); a target is otherwise set
  after the load (`particles.set-targets`, F-PART-2). A STAR file with several tomograms opens the first, by
  `config.particles.star.tomograms` (`first`, `all`, `ask`: Open files shows the tomograms once the format is known); the
  source form changes it after the load.

### MolViewSpec

- `data.load-mvs` takes a URL, data, a file, or bytes of an `.mvsx`; options: keep the camera or only its orientation,
  append the snapshots or replace them, which snapshot first, the Mol\* MVS extensions on or off (F-LOAD-7).
- It runs the MVS runtime on the wrapped engine, which writes the engine's tree directly (the truth for `data`, A1) and
  its snapshot list: `.mvsj` is parsed, an `.mvsx` is read with its files registered as
  assets, then `loadMVS` builds the snapshots. The MVS behavior is registered in the engine when the composition
  includes the `mvs` feature; without it, MolViewSpec is not a known format.
- Its snapshots fill the session's `snapshots` level (EC-58); in the first version they are translated from the
  engine's snapshot list after the load, as [session.md](session.md) says.

### SeqViewSpec and the sequence link

- The `sequence` feature owns one Seq\* viewer per plugin, created headless (`createSeqViewer(spec)` with no element;
  the plugin imports seqx-viewer's headless modules (the spec model, the ports, `StructureSide`) through its subpath
  exports, never its `src` by path and never its views, until they move into seqx-core with Seq\*'s next slice:
  packages.md); the default UI mounts it in the sequence pane of the split stage, above the canvas and never over the
  structure (F-SEQ-1). A host with no UI still has the sequence model,
  its commands and its link.
- `data.load-svs` reads a SeqViewSpec (JSON, or a `.seqx` archive through Seq\*'s `readArchive` with its limits) and calls
  `viewer.load`; structures an archive carries open as files; the spec's issues are the load's issues (F-LOAD-8).
- **The structure link is Struct\*'s to write** (no adapter exists yet): a `StructureSide` in the `sequence` feature
  (there until a second host asks, then a package of its own) that (1) describes each loaded structure to Seq\* (a structure description built from the model's tables, given as
  nodes the sequence spec's source serves), (2) keeps a table from Seq\*'s units and positions to the engine's
  elements and back, joined once per structure and looked up per message, (3) bridges hover, selection and focus
  both ways through the plugin's own models (`plugin.models.hover`, `.selection`, `.focus`, `.camera`), never the
  engine's managers directly. Echoes, rate and the size gate are Seq\*'s (EC-125: its `DefaultSyncLimits`, hover past
  2,000 runs or 20,000 positions, select past 20,000 runs or 200,000 positions, light whole chains; the band says
  "whole chains" muted while gated; `config.sequence.syncLimits`); a frame rebinds the table without rebuilding the
  document (F-SEQ-7, EC-114).
- **Ensembles** (EC-349): all models shown as structures under one group have one Sequence node, the group's; a hover
  in the band lights the residue in every shown model (`config.sequence.ensemble`: `group`; `model`: a node per
  model). A trajectory's band lights the shown model only.
- **Track order**: the spec's: ruler, letters, secondary structure, then extensions' tracks in composition order; a
  track moved in the Sequence node's inspector is a sequence edit (one step, F-HIST-2).
- A SeqViewSpec whose structures match nothing loaded loads anyway, says which it could not link, and links when the
  structure arrives (EC-59).
- **One undo stack**: Seq\*'s spec edits join the plugin's history through `hostHistory`; Seq\*'s commands are
  registered in the plugin's command manager under `sequence.*`; its key bindings are merged into the plugin's
  keymap, where a conflict is decided by the composition (the plugin's binding wins unless the spec says otherwise).

### Sessions

- `.molsj` (the tree) and `.molsx` (the archive) are the session's own files; `session.open` reads them, and reads
  `.molj` and `.molx` through the v5 translator; neither v5 form is ever written. Everything else is
  [session.md](session.md): what opens first, what a partial open does (EC-140 … EC-148), the translation (EC-160 …
  EC-171).

### Opening files and drops

- `data.load-files` (`plugin.api.data.loadFiles({ files }, { origin })`, generated like every helper) is the one
  dispatcher, headless: it sorts the files into sessions,
  MolViewSpec, SeqViewSpec, scripts and data by the registry, then:
  - a session replaces the scene; several sessions: the first opens, with the warning "Opened <name> only: a
    session replaces what is loaded" (EC-56);
  - MolViewSpec files are merged into one load, the snapshots of the later ones appended (`config.files.mvsMultiple`:
    `merge`; `first` opens only the first, with a warning);
  - a script opens the Console with it in the composer, its files as chips, run only by Enter (security.md);
  - data files load beside whatever opened, one step for the gesture;
  - unknown files fail listing the known formats; the rest still load (EC-55).
- The default UI's drop target is the shell's (`@molstar/ui`'s drop handler on the shell) with an overlay that lists
  the readable formats from `plugin.models.formats`; it reacts only to drags carrying files. Open files (Home's
  picker) calls the same dispatcher. A host without the default UI calls it from its own drop target.

### URL parameters (the app's)

The app reads its URL once the plugin is ready and turns each parameter into an option or a command run with origin
`url`; the plugin knows nothing of URLs. Names are case-insensitive, the first of a repeated name wins, empty values
are absent, unknown names are logged once, invalid values ignored (EC-244).

| Group | Parameters | Becomes |
|---|---|---|
| Load, in this order | `snapshot-id`; `snapshot-url` (+ `snapshot-url-type`); `structure-url` (+ `-format`, `-is-binary`); `mvs-url` or `mvs-data` (+ `mvs-format`; both is an error); `pdb`, `pdb-ihm`, `emdb`, `afdb`, `model-archive`; `url` (+ `url-format`, `url-is-binary`); `svs-url` last | `session.open`, `data.load-url`, `data.load-mvs`, `data.load-entry`, `data.load-svs` |
| Load modifiers | `all-models=1`, `assembly=<id>` | options of the structure loads; alone they load nothing |
| Renderer | `pixel-scale`, `pick-scale`, `transparency`, `resolution-mode`, `power-preference`, `graphics-backend`, `allow-major-performance-caveat`, `disable-antialiasing`, `illumination` | the plugin's canvas config |
| Canvas and data | `bg-color`, `viewport-focus-behavior`, `palette`, `pdb-provider`, `emdb-provider`, `map-provider`, `volume-streaming-server`, `volume-streaming-disabled`, `state-server` | config |
| UI | `hide-controls`, `show-toggle-fullscreen`, `hide-rail`, `splash=off` (the only splash value: the glass splash or none), `restore`, `debug-mode`, `timing-mode` | the viewer spec's options |

Home opens at start only when the URL loads nothing (F-HOME-2).

### Failure and partial states

| Situation | Behavior | Cases |
|---|---|---|
| An entry, URL or component already loaded | Said in the status line with "Load a copy"; nothing loaded, no step, unless a copy is asked | EC-50 |
| A load fails or is aborted | The checkpoint restored; a result with a code and a hint, in the status line with Retry (aborted: "Cancelled …") | EC-51 |
| An unknown format, given or dropped | Fails listing the known formats; other files in the gesture still load | EC-52, EC-55 |
| A file of a lazy extension | The extension loads first (a status task), then the file; its failure fails the load with Retry | EC-54, EC-220 |
| Formats registered after start | The overlay and Home show them | EC-57 |
| A session naming a missing extension; parts that cannot be made; nothing made | See [session.md](session.md) | EC-140 … EC-142 |
| A SeqViewSpec matching no structure | Loads, says so, links later | EC-59 |
| A MolViewSpec with an invalid snapshot | The load fails before anything changes (the runtime validates every snapshot first), naming the snapshot and the issue | EC-58 |

### Load actions and the models Home reads

- **The load-action registry** (`plugin.models.loadActions`): each entry a command (`data.load-*`, an extension's
  import command, or an engine action run by `data.run-action`) with a title, a one-line description, an order and a
  `when`; the composition's built-ins first, then the extensions' in composition order. Home draws every entry as a
  well, the first open (views.md); a host lists the same. MolViewSpec, SeqViewSpec, sessions and scripts are formats,
  not entries: they open through Open files, Download file and Download (data).
- **Their params** (each the command's own, drawn by the one form; the first group always shown, the rest the form's
  own groups):

| Action | Command | Shown | Its other groups |
|---|---|---|---|
| Download structure | `data.load-entry` | source (PDB, PDB-IHM, AlphaFold DB, Model Archive), ids | assembly, representation preset, models as frames or as structures (F-TRAJ-5), the database provider (F-LOAD-13) |
| Open files | `data.load-files` (`plugin.api.data.loadFiles`) | the picker and its drop target | format (`auto`), label, models, assembly; a particle format's read params once the format is known (the source form, F-PART-7) |
| Download density | `data.load-volume` | source (the entry's map from the density server: 2Fo-Fc and Fo-Fc, or EMDB), id | the iso level (1.5 σ, F-LOAD-6), whole past `config.data.volume.maxBytes` (EC-352; streamed is `volume.set-streaming`) |
| Download file | `data.load-url` | URL, format (`auto`) | binary (`auto`), label, models, assembly; a particle format's read params, as Open files |
| Load trajectory | `data.load-trajectory` | model (file or URL, with its format), coordinates (file or URL, with its format) | periodic boxes file |
| Download | `data.load-data` | data (text or base64), format | binary, label |

- **The session summary** (`plugin.models.session.summary`, session.md): the current session as data, absent while nothing is loaded:
  `{ title, structures, atoms, volumes, others, text }`, `text` the line Home shows ("1CBS · 1,213 atoms", "3 structures ·
  12,410 atoms · 1 more"; atoms left out while counting). Clear (`session.clear`) shows only while it exists; it asks nothing (Undo in the status line).
- **The annotation offer** (F-LOAD-12, `plugin.models.annotations`): after a person's load, a structure carrying an
  annotation beyond the built-ins (a confidence score, validation, an extension's provider whose `applies` holds) is
  offered once per structure in the run: "1CBS has validation data" with Show (`annotation.apply`, one step) and
  Dismiss, in the status line and on Home's line until answered. Never for a `url`, `file` or `host` load, never kept
  in the session. It is a behavior, `annotation.behavior.offer-on-load` (on; on a `loaded` event of origin `person`, it
  runs `annotation.offer { structure }`, a `view` run writing the offer).

## Defaults

- **The drop overlay**: the whole viewer dimmed under a centered card "Drop to open", with the readable formats as a
  wrapped list of chips grouped by category (Structures, Volumes, Trajectories, Particles, Sessions, MolViewSpec, SeqViewSpec,
  extensions' kinds), a line "A session replaces what is loaded"; light and dark from the tokens; at phone width the
  list collapses to the categories.
- **Home's load actions**: the registry above, drawn in [views.md](views.md).

**Mock**: `Viewer/Home` (the drop overlay mock retired; drags with and without files).
**Precedent**: the file drop of desktop editors (one overlay, what it accepts listed).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.data.providers` (`pdb`, `emdb`, `map`) | PDBe | Mol\*'s default | RCSB |
| `config.volume.streaming.server` | the provider's | follows the provider (one `config.volume.streaming` area with views.md's radius, detail and levels) | a URL; off |
| `config.data.volume.isoLevel` | 1.5 σ | readable on most maps | absolute |
| `config.mvs.extensions` | on | MolViewSpec files written for Mol\* use them | off |
| `viewerSpec.files.dropTarget` | on with the default UI | the commonest way to open a file | off (a host handles drops) |
| `config.sequence.keysOnConflict` | the plugin's win | one keymap, the viewer's first | Seq\*'s win |
| `config.sequence.syncLimits` | Seq\*'s `DefaultSyncLimits` (hover 2,000 runs, 20,000 positions; select 20,000 runs, 200,000 positions) and `residues`: 50,000 (past it whole chains light; measured in the sequence slice) | one rule for both modules and for the band's per-residue links; a frame stays cheap | a host's; per call |
| `config.sequence.ensemble` | `group` (one Sequence node for an ensemble) | one band for one molecule's models | `model` |
| `config.files.mvsMultiple` | `merge` (snapshots appended) | a story split over files opens whole | `first` |
| `annotation.behavior.offer-on-load` | on | a person learns what their data carries | off |
| `config.sequence.maxChains` | 500 | past it the band lists entities and opens one chain at a time (EC-350) | any |
| `config.data.fetch.slowMs` | 2,000 ms | past it a fetch is a task with Cancel (EC-351) | any |
| `config.data.volume.maxBytes` | 512 MB | a larger map is offered streamed or downsampled, never loaded whole silently (EC-352) | any |

## Rejected alternatives

- **A MolViewSpec loader of Struct\*'s own now**: rejected; the runtime needs the engine's state, snapshot, asset and
  markdown managers, and wrapping the engine whole gives them (the author, 2026-11-24). Revisited when MolViewSpec
  takes a port.
- **The engine's drag-and-drop manager as the dispatcher**: rejected; its handlers run in registration order with no
  notion of a session replacing the scene or of one step for the gesture.
- **URL parameters in the plugin**: rejected; a URL is the app's (an embedding host has none), the plugin takes
  options and commands.
- **The Seq\* viewer created only when the UI mounts**: rejected; the link, the sequence commands and SeqViewSpec
  loading must work headless.

## Consequences

- The plugin gains `plugin.models.formats`, `plugin.models.loadActions`, `plugin.models.session`,
  `plugin.models.annotations` and the `data.load-*` commands (`data.load-files` the dispatcher) ([commands.md](commands.md);
  the models in plugin-context.md's table); the `sequence` feature gains the structure adapter, the first Mol\* adapter for the new
  Seq\* (a lane of its own, with tests on a two-chain fixture and a trajectory).
- The default UI gains the drop overlay (a part of the shell view) and Home's load actions.
- The app gains its URL reader, tested as a table of parameters to commands.
- Performance representatives: a drop of ten files is one step and one commit; the format list read by the overlay
  allocates nothing per drag-over event; the structure link's lookup table is built once per structure (a guard in
  the sequence feature's tests, at the size gate).

## Tensions

- **The engine's registry is the truth for formats, the plugin's list is a mirror.** Settled for now: the list is
  derived from the registry plus the stubs; it moves to the plugin when formats leave the engine.
- **SeqViewSpec structures vs loaded ones**: matching by entry id and chains is heuristic; a spec naming a structure
  by a source the plugin did not load stays unlinked. Carried.

## Self-check

- Claim: every load goes through one dispatcher and one command family. Negated: a part loads by itself (an
  extension's panel calling the engine). That world explains drops that skip the session rule and loads with no undo
  step; so the extension rule ([extensions.md](extensions.md)) makes the command the only path.
- Claim: URL parameters are the app's. Negated: the plugin reads the URL. That world breaks two viewers on one page
  (EC-240); kept as decided.

## In the specs

| Decision | Where |
|---|---|
| Every load is a command with one result shape | plugin › Loading |
| The format registry as a reactive list; detection order | plugin/loading › Loading › Formats |
| MolViewSpec on the wrapped engine | plugin/loading › Loading › MolViewSpec |
| The sequence feature, its adapter and one history | plugin/loading › Sequence |
| The files dispatcher and the drop rules | plugin/loading › Loading › Opening files |
| The drop overlay | viewer › Shell › Drop |
| URL parameters | design-only: the app's, documented in the app's README |

