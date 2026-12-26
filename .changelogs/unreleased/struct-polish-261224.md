## MVS

- [5.x] Preparing the shaders of a story's animations builds a shape once per kind, not once per frame: a story of 1,800
  frames of a large mesh is there seconds after it is read, not half a minute
- [5.x] A story's text and commands name the files of its own `.mvsx` by path (`./a.mp3`, `sound/b.mp3`), not by the
  bare name of the first archive that has one; a bare name is still found, in its own archive alone. A snapshot entry
  says where its document is from (`sourceUrl`), without the password of its address
- [5.x] A frame of a step's animation that waited is no longer applied over the next step (the last step's scene was
  made again, and stayed where the next step has no animation)
- [5.x] A camera that a MolViewSpec step animates (`include_camera`) moves on a page that draws no oftener than its
  frames come (it stood still)
- [5.x] The shaders of a story whose steps set a level of detail (`lod`) are all prepared before it plays
- [5.x] MolViewSpec files with a camera load in a plugin without a canvas (they threw); their snapshots keep the camera
  and the canvas settings
- `loadMVSDocument` (`@molstar/mvs/load-document`): a document an app writes again as its state changes. An update
  writes what the document says differently from its last load and leaves the rest: unchanged parts are not rebuilt nor
  files read again, what others added or changed stays (of a picture its color, size and each param apart), and the
  camera moves only when the document says it differently
- A new stories viewer, `molstar.org/stories-viewer/v2/`: a page for reading a MolViewSpec story, on Struct\*. Each
  address of `v1/` works there; the first stays, its elements and script too. The scene and the text at any size, a
  phone's too, light and dark; the step in the address (`#key`); another background, illumination, shadows and outlines
  over the story (View); a picture, video or 3D model of what is seen, and the story's file (Export)
- `@molstar/mvs-stories`: a MolViewSpec story in a web page by one tag, `<mvs-story src="story.mvsj">`, from a CDN or
  npm. It takes the page's font, is light or dark as the page is, loads as it comes near, and tells its steps by events
- Struct\*: `createStructCanvas` takes `scroll: 'page'`: the wheel and a finger scroll the page until a press in the
  picture, as with `mount`. `config.security.folders`: more folders whose files are the page's own
- `@molstar/ui`: a view in a shadow root has its transitions and edge fades (`@property` is registered with its
  document); `MarkdownHost.link` may answer with a state, and the link is drawn by what it is now
- `canvasProps`, an option of the MolViewSpec load: the canvas settings a story's steps start from
- A `ref` that moves to another node in a document is written in place: the node is not made again
- `loadMVSX`: `addressByFile` addresses each file by its own bytes, so that one an archive shares with the last is not
  read again; the result lists the addresses (`urls`)
- [5.x] A theme by name among a representation's colors is drawn with the data it reads (secondary structure under a
  colored residue was one color)

## Core

- Color theme `chain-id`: colors by a structure's place in the scene also when it was first drawn before it had one; its
  legend shows the colors drawn, for a further structure too
- [5.x] State: what depends on a node that was itself made again only because of a dependency is made again too (a
  measurement on a trajectory of a topology and coordinates kept the old coordinates when those changed); a node whose
  dependencies came out unchanged is not
- [5.x] State: a value that names its data (a color theme `external-volume` or `external-structure` with a MolViewSpec
  `ref`) is a dependency on the node of that name, from the first evaluation on, and is painted again when that is made,
  moved to another node or deleted. An animated or edited representation failed ("Cannot depend on a non-existent
  transform") and was not drawn; one whose data was still to come, or changed, kept its colors
- State: `registerRefResolver` takes `indexNames`, the nodes that have names. A value whose data is missing, is made
  from the node itself or closes a cycle no longer fails the node or the update: it is evaluated without it, with a
  warning in the log (`State.unresolvedNames`)
- [5.x] A pinch on the canvas follows the fingers at any frame rate (it zoomed several times too far); `zoomSpeed` is
  the wheel's and the drag's
- [5.x] A click that slips a pixel or two no longer turns the camera: `InputObserver` emits no `drag` until the press
  can no longer be a click; `ClickInput` has `time` and `touch`
- WebGPU: molecular, Gaussian and blob surfaces of several units made together (a structure's glycans, ligands and
  waters) are right on Apple GPUs, where they were torn black triangles: Apple's Metal compiler lifted a read out of a
  loop, and units shared pages of vertices
- WebGPU: the memory of surfaces' triangles let go (levels of detail a view left) is given back also where another
  surface was being made as it came due, or a surface had moved to other buffers: it was kept till the next was removed
- `State.evaluating`: the cell whose transform runs now; `State.withinTransaction`; `State.updateOptions`: those of the
  update that runs now
- Many structures loaded in one update are numbered without a walk of all for each (a thousand took seconds)
- `AssetManager.ResolveOptions.partition`: bytes read for one partition are not given to another; `Asset.Wrapper.asset`
- `DefaultAssetManager`: `maxBytes` is what a reader accepts, no part of what is asked for: reads with different bounds
  share one download, refused to the one it is too large for
- `AssetManager.keep` (optional): the bytes of an asset kept past its last holder, to hold it again without a read
- `PluginState.setSnapshot`: `signal`, aborted while the data is made it applies nothing more
- `bounded` (`util/assets-policy`) ends at an abort whatever the read does with its signal; a cell stopped by an abort
  is not logged as an error
- [5.x] A drag, a wheel, a pinch or a camera key during an eased camera move stops it where it is and goes on from there
  (the move went on and the turn was lost); `CameraTransitionManager.stop`
- `colorWords` (`util/color/names`): a color by its name, else its hex
- The canvas's scale line has a halo as its label has (`labelOutline`, `labelOutlineColor`), in an exported image too
- [5.x] `fileToDataUri` works in Node, and gives an SVG its type

## IO

- [5.x] DCD, TRR and NetCDF trajectories and MTZ reflections read bytes that are a view of a larger buffer (a file
  inside an archive); they failed
- [5.x] Big-endian DCD trajectories open (they failed with "dcd bad format, format string"), and X-PLOR's (read as
  CHARMM's). A DCD's title is read whole, and its cell's gamma angle is right (it was read from the wrong place)
- [5.x] Reading a TRR trajectory or a DSN6 map leaves the file's bytes as they were: they were swapped in place, so a
  second read of them, or a saved state, had wrong coordinates or values

## Queries

- [5.x] `within` measures from atom center to atom center, as `around` and `expand` do: it added the atoms' radii, so
  `within 5 of organic` took in atoms farther than 5 Å; with an empty target it selects nothing
- `expressionValidationIssues`: `requiredArguments` reports arguments left out; an unknown name says the one that was
  meant, an argument that is `undefined` is told as such. The builder's symbols return `Expression.Apply`: a variable
  that later holds another expression is typed `Expression`
- `expressionValidationIssues`: `argumentTypes` reports an argument certainly of another type than its symbol declares
  (a number for a test) and a text compared with a number; one nested past 1,000 calls is an issue, not a `RangeError`
- `MolScriptBuilder.ammp`, `acp` and `atp` say a property they have not, and the one that was meant
- MolQL: a pattern is asked once of each long text (an entity's description), not of each atom that has it
- [Breaking] MolQL: a pattern (`core.type.regex`) from a text, a file or a link always ends: it is run by the library,
  not by `RegExp`, with a bound for the whole query. Look ahead and behind, `\1`, `\p{…}` and `(?i:…)` are refused
  there. Migration: write such a pattern in code with `MS.re(…)`, or mark an expression you answer for with
  `trustPatterns(…)` (`@molstar/struct-query-language/language/regex`)
- MolQL: a query has a bound for its calls, patterns and texts, and those of one load, or one change of a plugin's
  scene, one together: about a minute of work for a ribosome. Those past it fail with the reason, said once; Retry runs
  one alone. An animation whose frames ask too much stands still, and says so
- A scene whose queries take long (several hundred selections of a ribosome) no longer holds the page: it answers
  meanwhile, the load's row says how far it is, and ✕ stops it with the former scene back
- MolQL: a query asks a chain, a residue, a name once instead of each of its atoms, and a list of alternatives
  (`resi 1 or resi 2 or …`) in one go: selections of a large structure are several times as quick, and lists of 20,000
  terms are read and run (they ended with "Maximum call stack size exceeded")
- [Breaking] Selections as text (PyMOL, VMD, Jmol, ChimeraX, MolScript): 600,000 letters and 200 brackets in one another
  at most. Migration: a longer list goes in as MolQL (`MS.set(…)`)
- [5.x] Selections as text: 300 brackets that are not closed, or a long list that is not read, no longer take seconds to
  say so; reading a long one is about ten times as quick
- `Pattern` (`@molstar/core/util/pattern`): regular expressions of somebody else's, in time that grows with the text's
  length times the pattern's
- [5.x] MolQL: a regular expression with the flag `g` or `y` matches every atom from the start of its text (it went on
  from where the last atom's match ended, so about half were left out)
- MolViewSpec documents, sessions and links: where a query's pattern is refused, that part selects nothing and an issue
  says why; the rest opens, and a session saved again still has the query. A page's own document may have any pattern
- `compileScript` takes `words`, what an application adds to PyMOL's, VMD's or Jmol's selections, and throws
  `UnknownWordError` for a word nothing has
- PyMOL selections: names in any case, wildcards (`name C*`), element lists (`elem C+N`), insertion codes, `bychain`,
  `metals`, `model 1cbs`; a list may use commas (`resn LYS,ARG`), a range of any size is quick
- [5.x] PyMOL: `ss L` selects the loops (it selected the helices and sheets), `ss 'H'` the helices (it was read as a
  loop)
- [5.x] PyMOL, VMD, Jmol: a word is read whole. `chainbreak` was the chain "break", `polymer inorganic` was
  `polymer in organic`; both are errors now, as `chainA` without a space is
- [5.x] PyMOL: `like` and `in` compare residues by the authors' numbers (every water and ligand was the same one)
- [5.x] MolQL: `atom.bond-count` is evaluated, so `bonded` selects in PyMOL and Jmol; `metallic`, `sulfide` and
  `hydrogen` are read as bond types (they were ignored)
- [5.x] VMD: names listed after `name`, `resname`, `chain` and `element` may be spelled as VMD's words (`name CB CG`,
  `chain X`, `resname ZN`), start with a digit (`resname 017`), be a number (`chain 1`) or hold a prime (`name O5'`)
- [5.x] VMD: double quotes are a pattern (`name "C.*"`, `name =~ "C.*"`); they selected nothing
- [5.x] VMD: `noh`, `insertion`, `eq` and its kind, `not within 5 of …` and `not(…)` are read; `numbonds` is evaluated
- [5.x] VMD: `coil` holds bends too, `helix_3_10` the 3-10 helices, `extended_beta` the strands of every file,
  AlphaFold's too (it was empty there)
- [Breaking] [5.x] VMD: `index` is from 0, as in VMD, in selections, `label add` and `measure`. Migration: use `serial`
  for the atom number in the file
- [Breaking] [5.x] VMD: `structure H` is alpha helices, `G` 3-10, `I` pi, `B` bridges, `C` the coil: `H` was every
  helix, `B` every strand, `C` and `G` the helices and strands. Migration: `helix` for every helix
- [Breaking] [5.x] VMD: `same residue as` is the residues themselves, not all with that number. Migration:
  `same resid as`
- [Breaking] [5.x] VMD: `residue` is refused (VMD's own count of residues, it was read as `resid`). Migration: `resid`
- [Breaking] [5.x] VMD: a word that VMD does not have is an error that names it (`chian A` selected nothing,
  `not chian A` everything), as is `chainA` without a space. Migration: correct the word
- [5.x] Jmol: `helix`, `sheet`, `turn` and their kinds select those (they added every loop), `structure = 3` and
  `structure = 0` what they name; `within(4.5, …)` takes a decimal; many open parentheses no longer hang
- [5.x] MolQL: `3-10` is a secondary structure flag as documented (it was ignored, which selected the opposite); an
  unknown flag is an error
- [Breaking] [5.x] VMD: `within … of`, `exwithin … of` and `same … as` take everything to their right, `and` and `or`
  too, as VMD does (`water within 5 of protein and name CA` was the waters named CA), and so does a word right before
  another selection (`protein name CA or water`). Migration: parentheses where it should end,
  `(within 5 of protein) and name CA`
- [5.x] VMD: `^`, `**`, `%` and a minus sign are read (`x^2 < 25`, `resid % 2 = 0`, `-x < 5`)
- [Breaking] VMD: a comparison of two numbers (`5 < 6`) is an error. Migration: compare a property
- [Breaking] [5.x] PyMOL: operators bind as PyMOL's do: `in` and `like` before a later `or`, `gap` before `and`, `or`
  and `not`, `bound_to` before `or`. Migration: parentheses for another order
- [5.x] PyMOL: `organic around 5 and polymer` (`expand`, `extend`, `or` too) and spaces inside parentheses
  (`( chain A )`) are read
- [Breaking] [5.x] PyMOL: `ss ''` is what is neither helix nor sheet, ligands and water included (it selected the
  helices and sheets). Migration: `ss H+S` for those
- [5.x] PyMOL `gap`, and MolQL `within` with `atom-radius`, measure between the atoms' surfaces: they select other atoms
  than before
- [5.x] PyMOL: an address names a residue too (`A/LYS/CA`, ``/1cbs//A/LYS`20/CA``), `*` is any in its fields
  (`/1cbs/*/A/*/CA`), and its entry may have dots and dashes
- [5.x] A range that ends before it begins (`resi 60-45`, `A:60-45`) is an error that says so; it selected nothing
- [5.x] Jmol: text in quotes is compared (`chain = "A"`, `atomname = "C*"`, `resno = "5"` selected nothing), `LIKE`
  minds the case, `0` is the residue 0 (it selected everything), `connected`, `nucleic`, `dna`, `purine` no longer throw
- [Breaking] [5.x] Jmol: `structure LIKE "h*"` is an error (it selected the wrong residues). Migration:
  `structure = "helix"`
- [5.x] MolQL: a symbol that takes a list may be called with none (`bond-flags`, any bond where bonds are counted; it
  threw)
- `data.load-url`, `data.download` and `data.load-trajectory` take a URL as their form gives it. Without what they load
  they and `data.load-entry` are refused, naming the argument (a run without it loaded the example their form starts
  with)
- [Breaking] [5.x] Jmol: `not`, `and` and `or` without a selection are errors (each was a residue of that name, so `not`
  selected nothing). Migration: brackets for such a residue, `[AND]`
- [5.x] Jmol: a selection that cannot be read says what to write (`chain foo`: `chain = foo`)
- The command menu's Load structure starts with the source's example id, as Home does: Enter loads it, typing replaces
  it
- An id typed in the command menu is its first row: `1jj2`, `pdb_00001jj2`, `AF-P69905-F1`, a UniProt accession (its
  AlphaFold DB model), and a file's web address ("Load 1JJ2 from PDB"; a session's or a MolViewSpec's says that it
  replaces the scene). A number alone (`1000`) is listed and not chosen by Enter. A source of `config.data.entries` says
  its ids with `reads`; a part adds rows of its own with `menu.rowsOf`
- `data.load-data` without a `format` reads mmCIF; it says so only where none was given
- [5.x] CIF: a file that cannot be parsed no longer writes to the console
- A param may be `isRequired` (a command's field `required`): a run without it is refused before defaults are filled in,
  and the catalogue says so; its default is what a form starts with
- Coloring by `helix`, `sheet`, `ss H` or `structure H` works before the secondary structure was drawn; MolScript may
  call an extension's symbols; a mounted extension's target keywords are said to be left out
- PyMOL labels in the Console: `index` and `id` print the numbers `index` and `id` select
- A PyMOL or VMD selection that cannot be read says where, and what to write instead
- ChimeraX selections (`chimerax: /A:45-60`, `chimerax: ligand :<5`) in targets, the command menu and the Console's
  commands, and as a plugin's language; structures have numbers for them (`#1`, `plugin.models.scene.numberOf`). Docs:
  ChimeraX selections
- ChimeraX's commands in the Console, the command menu (`chimerax …`), `script.run` and `.cxc` files (beta): open,
  close, show, hide, style, surface, color, label, name, select, view, matchmaker, save and more. The Scene panel shows
  structures' numbers when there are several, or while ChimeraX's text is in use. Docs: ChimeraX selections › Commands
- Several structures are colored one after another in the palette (carbons, chains, models, structures), as in v5, also
  when they come at once; Undo, an opened session and a structure made again by a preset keep their colors. MolViewSpec
  stories look as in v5; `structuresApart` of `data.load-mvs` tells the structures of an app's own `document` apart, as
  parts and a builder given to a mount do
- A structure keeps its number (`#1`, `#2.1`) whatever it shows, in a saved view too, and no two have the same one.
  Structures of one name are told apart by their models (`1GRM model 3`), and by their numbers in what a superposition
  says
- The last color or transparency given to an atom wins, also where an earlier one was given to the same atoms before
  another (red, a residue blue, red again); hiding a part again hides it, and showing a part of what is hidden brings
  back the look it had. Colors that lie wholly under a new one leave the list
- A coloring in a script (`color bychain`, `spectrum b`, a VMD rep's) replaces the colors given to its atoms before. In
  the viewer they stay over a new theme, and its message says so. `representation.clear-layers` takes a `kind` and
  `types`
- PyMOL's `sele` is what is selected in the viewer, until a `select` saves one
- A JPEG asked for in Node is refused before the image is rendered; in a script a warning, and the script goes on
- `select` in the Console selects the atoms named, not their whole residues
- A named selection used inside a query (`mine and name CA`) is in the structures it was saved in only
- A named selection stays when its structure is shown another way (a preset, a unit cell, every model): only removing
  the structure ends it, and Undo brings it back
- Undo of a script gives back the selection there was before it
- `png` and `save` in a script give the image as it is at their line: a browser downloads it, `script.run` returns it in
  `files`. They gave no file before
- A link's, an address's or a file's script saves and sends nothing: `export.image` and every other export refuse it
- PyMOL's `spectrum b` colors from the lowest value to the highest, the way its palette is written, or between `minimum`
  and `maximum`
- Names for selections are one list: one saved in the viewer is a name in the Console and the other way round, in PyMOL,
  VMD, ChimeraX and Jmol text, and a session keeps them. A name is the atoms it was saved with: a structure loaded later
  is not in it; `selection.save-named` takes `onExisting`
- A selection over two copies of one file keeps each copy's own atoms, saved, drawn or colored
- `A:45,46` is both residues, not 45 alone
- PyMOL, VMD or ChimeraX commands as a page's picture: `mount('app', pymol('fetch 1cbs; as cartoon'))`, `vmd(…)`,
  `chimerax(…)`, and `run(view, …)` for a script's answers and images (`@molstar/command-language-extension/mount`). An
  update with more lines keeps what the reader changed, and the camera stays where they turned it until the text comes
  to another view, also where a text fails. A path of the reader's own disk (`/Users/…`, `C:\…`, `file:`) is asked of no
  server
- Camera commands in a row (`zoom organic; turn y, 60`) each go on from the one before
- A script that loads and then zooms (`fetch 1cbs; zoom organic`) ends where it zoomed; other commands no longer wait
  for its downloads
- Words of your own in PyMOL, VMD, ChimeraX and Jmol selections and in the Console's commands: a name for a selection, a
  value for each residue (`conservation > 0.8`), a command. `plugin.targets.addWords`, or `words` in an extension; a
  word nothing has is an error that shows how to add it. Docs: Adding words; example: `examples/struct-own-words`
- PyMOL commands in the Console take the target words too (`show sticks, protein`)

## Apps

- [5.x] The Viewer's service worker no longer deletes the caches of other apps on the same origin
- Pages written for 5.x that load `molstar@latest` keep working: `Viewer.create` takes `preferWebgl1` (as
  `graphicsBackend: 'webgl1'`) and the extension's old name `mp4-export`; an option or an extension that does not exist
  is skipped with a warning (it stopped the viewer). The MolViewSpec example files are back at `examples/mvs/` too
- The Viewer page's `prefer-webgl1` and `pick-padding` do what they say (`pickPadding` is an option)
- `molstar` has an entry of its own: `mount`, `structure`, `show` and the other parts of a scene, `createMount`,
  `Parts`, `MolViewSpec`, `features()`, `panels()`. From npm with types; from a CDN as a module
  (`build/view/molstar-view.js`, no CSS file) or a plain script (`build/view/molstar-view.global.js`, all but the
  panels). Beside the classic viewer's script, in either order, the global `molstar` has the names of both
- `representation.set` takes `ball_and_stick`, `sticks` and `surface` too, and `show` takes `ball-and-stick`. An unknown
  representation or color theme is answered with the nearest name, or all there are; a model or frame that is not there,
  with how they are counted
- `mountSequence('letters', view)` of `molstar` shows the sequence of a mounted structure, linked with it;
  `mountSequence('letters', 'MPNFSGNWK')` letters of one's own (alone in `build/view/molstar-seq.js`)
- `molstar`'s types beside its module on a CDN, whole and without npm: `build/view/molstar-view.d.ts` (and for the
  document builder, MolQL and the sequence alone, files of their own). A page is checked with them: the readme, "Check a
  page". `build/view/molstar-view.md` lists every part, word and command; the readme says what to use for what
- [Breaking] A command given a target that is `undefined` (`{ target: e.at }` of a click on nothing) is refused, not run
  on the selection or on everything. Migration: run it only where there is a target, or leave the key out
- A malformed GRO or MOL2 file says what it lacks, where it said "Invalid array length"; empty lines after a GRO file's
  last frame are read past [5.x]
- A color theme or a preset that is not there names the nearest or all, or the extension that brings the theme
- The docs as Markdown (`…/<page>.md`), listed in `llms.txt`; a page on a structure in a web page
- `createMount` takes features and extensions in lists or still to come (`import(…).then((f) => [f.Tools])`), refuses
  what is none, and is typed by its specs
- `PluginConfig.General.PreferWebGl1` of the classic global is read as `graphicsBackend: 'webgl1'`; a `PluginConfig`
  item that does not exist warns once
- `molstar/lib/…` of 5.x throws an error that says where its modules went

## Struct\*

- The canvas moves once as a structure loads, before it is drawn: the sequence band has its room from the moment the
  structure is built, and its code is asked for then (`models.sequence.coming`). It moved three times, after
- The app keeps the scene over a Reload that it offers after an update of the page, and asks first, with Save session,
  where not all of it comes back (a file of the person's, an address on the private network); a scene whose host is down
  can be tried again. In an embedded viewer the message only says it
- Saving a session says which addresses it will not read once opened: those on the private network, which only the
  person may read
- A session with a PDB, mmCIF core, XYZ, GRO, SDF, MOL, MOL2 or LAMMPS file, a topology, a trajectory's coordinates or
  particles opens with them; so do a drawn unit cell, a cut's shape, a density stream and a MolViewSpec scene's shapes.
  They opened empty, "not in this composition". One saved before opens now too: its data is in it
- `DataFormatProvider.transformers`: what a format's reader makes its cells with. A format that lists them is kept in
  sessions with no more to do; saving a cell that no part lists says so (`struct.session.unlisted-kind`)
- [Breaking] The particles are loaded at their first use: a particle file, a command, a session with particles. The
  start is smaller by 212 kB gzipped. The formats are listed from the start; `lazyDataFormat` does the same for an app's
  own format. `engine.state.setSnapshot` with particles loads them too. Migration: until that use the engine's
  registries hold no particle representations, themes of their scope, actions or animations (they were there right after
  creation). An app that reads them earlier, or sets a data tree alone (`engine.state.data.setSnapshot`), registers them
  first, all but the formats, whose names are taken (both from `@molstar/engine/particles-registry`):
  `for (const e of ParticlesRegistry) if (e !== ParticleFormats) engine.register(e)`
- [5.x] Extended PDB ids (`pdb_00001cbs`) load wherever `1cbs` does: PDB-IHM and PDBj entries, PDBe's X-ray densities. A
  file whose own id is extended gets its density stream, PDBe's validation and preferred assembly, ChannelsDB's tunnels
  and PDBe's assembly symmetry
- [5.x] PDB ids with no 4-character form (`pdb_1000axyz`, the only kind from 2027) are recognized as PDB ids
- A structure, component or volume that a MolViewSpec document placed (`transform`, a turn about a center too) is read
  where it is: superposing works from there (it said "Already superposed" to one 40 Å away), `move.pose` and the move
  handles show its place, `move.set` puts it where it says. Reset and removing a superposition put it back where the
  document has it
- Superposing by chains or TM-align with only a ligand selected in a structure uses its first polymer chain and says so
  (it failed). What a superposition passed over is in its message, under Superpose's result and in the Console
- [Breaking] Superposing by chains or TM-align with nothing selected takes the two chains whose sequences align best,
  proteins with proteins; it took the first polymer chain of each, so 1TUP's DNA was laid on 2OCJ's protein. The chains
  used are in the result (`chains`) and the message. Migration: to have certain chains, select them or name them in
  `targets`
- A superposition says two RMSDs, over all pairs and with those over 2 Å left out as ChimeraX does (`pruned`): "RMSD
  0.42 Å over 193 of 196, 0.97 Å over all". `fit: 'pruned'` places the structure by the second; ChimeraX's `matchmaker`
  does. TM-align gives the TM-score by either chain's length (`tmScore`, `tmScoreOwn`)
- Superposing by atoms that lie on one point or one line is refused: any turn about it fits as well
- `superposition.list` keeps a structure that was moved after it was superposed, or whose reference was, with
  `fits: false`, and Superpose says so in place of the old RMSD; Put back works on it
- A load that left out a too short id says so (`1cbs ab`); a too short id alone is no longer "loaded already"
- A PDB entry that is not at the server asked says where else it may be: another PDB server, or PDB-IHM, which the Log
  offers to load it from. An entry named twice in one load (`1cbs, pdb_00001cbs`) loads once
- `data.load-mvs` with `document`: an app's MolViewSpec, updated in place under that name. The focus, the selection,
  measurements and the app's own components stay, and so does what a person recolored, hid or removed until the document
  says it differently; a node that fails is an issue and the rest is shown; `retry` reads it again; updates of one
  gesture are one undo step. The update sent last is shown, whichever is read first; one it stood for answers
  `overtaken`, and is shown after all if the newer one fails or is stopped. The same document again is answered at once.
  The document reads as a file; `readAs: 'host'` for one the app wrote itself
- `mount(element, scene)` (`@molstar/struct-viewer/mount`): a MolViewSpec scene in an element of a page, from
  `createMVSBuilder()`, its JSON or an address. `view.update(scene)` takes the whole scene again, the last of several
  wins (`{ readAs: 'file' }` for one that is not the page's own); `view.on('click' | 'hover')` gives what was picked in
  the author's numbers and as a MolViewSpec selector (no `at` on nothing); `view.ready` never rejects; over the picture
  the page scrolls until the person clicks in it (`{ scroll: 'picture' }`: never), and arrows turn it; `{ guide: true }`
  prints each problem; `view.describe()`, `view.plugin`, `view.dispose()`. Example: `examples/view-in-page`
- [Breaking] A MolViewSpec selector with an unknown field (`{ chain: 'A' }`) selects nothing, and the message has the
  field to write; it selected the whole structure. Migration: write the field it names (`auth_asym_id`). In a document
  of an app a selector that matches no atom is told too
- A MolViewSpec format or representation in another program's word is refused with MolViewSpec's (`cif`: `mmcif`)
- `createMVSBuilder` takes a color as a page has it, `rgb(128, 80, 128)` or `hsl(…)`, and writes hex; a document with
  one is refused with the hex to write
- A MolViewSpec measurement's `custom.molstar_label_digits`: its text with exactly so many decimals
- `@molstar/model-archive-extension`: `@molstar/plugin-ui-v5` and `react` are optional peers, needed by its v5 part
  alone
- `@molstar/parts-extension`: a page's picture said in parts,
  `mount('app', structure('1cbs', show('cartoon', 'polymer'), color('red', 'resi 45-60'), focus('ligand')))`:
  `structure`, `show`, `color`, `label`, `distance`, `angle`, `focus`, `background`, `words`. Lists and functions of
  what was loaded are parts; `carbons` colors the carbons of sticks, `from` is the side a `focus` looks from, and a
  focus of the camera alone fills the picture; an update draws only what differs; `toMVS(view)` writes it as
  MolViewSpec. Example: `examples/parts-in-page`. `@molstar/parts-extension/parts` is the parts without the `mount`
- Parts: `superpose` puts one structure on another (by chains, TM-align, ligands, UniProt, atoms) and gives how well
  they fit; `translate`, `rotate` and `transform` move one; `definePart` is a part of your own, made with the plugin's
  commands; `type: 'symmetry_mates'` and `'symmetry'` show the crystal; `size` is the height of a measurement's text;
  `dihedral` measures a torsion; `spin()` turns the picture until the reader touches it
- Parts: a place may be MolQL, the expression that `MolScriptBuilder` gives (exported by `@molstar/parts-extension`), as
  well as a text; a mistake in it is an issue that names the symbol and its argument
- `superposition.measure`: how well structures fit and where each would go, nothing moved. A text in `targets` of a
  superposition is read in its own structure (it was refused where another was current)
- A scene in a page: `view.describe()` lists what is shown in the order the scene says it, what is hidden and what a
  person moved; a person's undo and redo are of what they did, never of what the page said, and one pressed while the
  page writes its scene waits its turn; `createMount(…, { features })` adds the commands of other features
- `view.describe()` says what was measured and what is selected: `distance 2.6 Å: A TYR 134 OH to A REA 200 O1`, angles,
  dihedrals, texts, lines and shapes with their places, a component's residues in place of "MolQL Selection", the
  person's selection; many are counted. Names out of a file never make a line of their own, an empty component is not
  said unless the page asked for it, an end names its structure and its alternative position where that is needed, a
  text written over a value is said, what is hidden is told from what the structure has none of, and a volume's level is
  said. A MolViewSpec `primitives` node's `custom.molstar_measurement` says what its children draw together
- `describe({ can: true })` on a view, a Struct\* plugin and a `SeqViewer` says what there is, in under 16,000 letters:
  parts or nodes, commands, the words of a place, themes, formats, settings, and what to import for what is not there;
  `{ can: 'representation' }` an area, a command or a word with its arguments and a line that runs on what is loaded (or
  what to load first), else a search, by the words people have for it (`isolate`, `bfactor`). `describe()` is new on
  `StructPlugin`, `SeqViewer` and `mountSequence`'s result
- Commands take a structure by its name in any case, its number (`#1`) or its ref wherever one is asked for
  (`structure`, `reference`, `ref`, `structures`, a target's text `1CBS: A:45`), as `describe()` and `scene.describe`
  print it. A name that several structures have is refused with the choices (`struct.scene.ambiguous`); a target takes
  all of them, and the run's message says so. Two structures of one file each have a number of their own
- `data.load-volume` refuses an `isoLevel` with no unit and says the form (`struct.volume.iso-level`)
- `config.history.limit` over 100 is kept in full, 0 is no undo, and no whole number is refused as the plugin is made
  (`struct.compose.invalid-config`); each stopped the plugin's updates
- A hover's or a click's label keeps its residue and atom on a busy machine: a line made late was dropped
- `element.molstar` is `{ version, describe, app }` on an element given to `mount`, `mountSequence`,
  `createStructCanvas`, `createStructViewerHost` or `createSeqViewer`, which has `data-molstar` until it is disposed
- `molstar`'s reference (`build/view/molstar-view.md`) lists the settings and the behaviors with their defaults
- A MolViewSpec primitive between two structures (a distance, a line) follows one that is moved after
- A name out of a file (an entry's, a residue's, a chain's) makes no line of its own in a message, a history step, a
  Scene row or a hover label
- `StateTransformer` definitions take `followsDecorators`: a dependency on a node is on its last decorator, so what is
  measured to a structure is evaluated again when the structure is moved
- A document written again draws its labels, lines and meshes as if loaded at once: their edge, place and opacity stayed
  those of the first
- A background a document says is shown whatever its color: black stayed white on a page's background. No longer said,
  the page's comes back and follows its theme
- A MolViewSpec story's background is shown in the viewer, by step: the theme's white or black lay over it. A step that
  names none has the theme's. A saved session keeps what each step's canvas says (background, effects): every step but
  the one shown lost it. What a session says of the look is checked: unknown items left out, numbers kept in range
- A session no longer changes the device or the behaviors through its story: in 6.0.0-dev.1 a step's `engine` record and
  a transition's frames could set multi-sampling, the viewport, the controls or the spin, or take the behaviors away,
  and it stayed after `session.clear`. A frame keeps its look alone; a spin saved in a transition (a v5 state's too) is
  no longer played
- Undo of a look change made on another step of a story keeps the shown step's background
- `StructThemesModel.ensure` loads any of the engine's color themes by name, so `representation.color-by` does
- A pointer event's `place()` gives what was picked as plain data, and a command's `target` takes such a place as it is,
  as it does whatever a part takes for one: a text, `{ around: 'ligand', radius: 5 }`, MolQL, a list of them. Its
  `residues` are a list of residues (`[45, 60, 72]`) or a range (`{ from: 45, to: 60 }`, `'45-60'`)
- [Breaking] The images a canvas background names by address are read through the plugin's read policy, each as who
  named it (they were read past it); so is what a story's step holds, whoever shows the step. Migration: an image from
  your own page may be a `blob:` or `http:` address when you say it as the host (`{ origin: 'host' }`,
  `readAs: 'host'`). Refused: those two from a person, a link or a file; an image on the private network that a file
  names
- The sounds and pictures a story's text and on-load commands name are found in its `.mvsx`, by their whole path (`./`,
  folders, percent-encoding), for as long as the story, an Undo step or a session has it: a story whose structures are
  on the web was silent. One the archive lacks says so (`struct.mvs.not-in-archive`). Of a story read from an address
  they are beside it, not beside the page
- A story with long animations of large meshes opens, where it failed with "Invalid string length". Saved in a session
  larger than one that opens, it says so (`struct.session.too-large`) instead of taking the page's memory
- A session saved from an `.mvsx` holds the archive's files: its structures, sounds and pictures open elsewhere
- An `.mvsx`'s own background images are read from the archive; a MolViewSpec's are asked about with its other hosts
- `CanvasHostCreateOptions.assets` and `HeadlessScreenshotHelperOptions.assets`: what a canvas reads them by
- Coloring, styling and presets take any target: PyMOL text (`chain A and resi 45-60`), an address (`A:45-60`), another
  composed language (they failed on all but keywords and MolScript)
- PyMOL selections may name a loaded entry (`1cbs and chain A`) and use a target's words (`protein`, `water`), and may
  start with a parenthesis; what is not a target says what one looks like
- Error messages say what to write instead: a selection in a language the plugin was made without, an unknown command
  (the nearest one, or the feature or extension that brings it), an unknown format (what reads it), data that is not its
  format (the reader's reason, how the data begins, the formats there are). A canvas whose element has no height is in
  `plugin.issues` too
- Coloring says what was colored ("Colored A:45-60, 129 atoms, in 1CBS"); a target that matches nothing is a warning
  with the chains there are (`struct.target.nothing`)
- `StructIssue.action`: what to do about an issue, in the Log
- A failed load says what failed and why, also at the field that names it on Home, until it is typed over or loads
- Escape in the sequence band ends the focus before it clears the selection, as on the canvas; also in a band mounted
  alone (`mountSequenceBand`)
- Back to the earlier camera, Add to selection, and Include, Subtract and Intersect with the selection are greyed with
  the reason while they cannot apply
- Scene: the eye in a density channel's inspector shows and hides the channel (it failed); every inspector's eye is
  named after what it hides ("Cartoon, Polymer")
- Scene: an eye in Entities says what is drawn, after a change of assembly, model or frame too; each copy of an assembly
  has its own (a chain with all of them off is off in the model too); a row with some of its atoms hidden, by the
  selection's Hide too, says "some hidden", and one press shows them all, leaving the rest hidden
- A preset keeps what is hidden, hidden
- Scene: a right-click or Shift+F10 on a row in Extras opens the menu its "…" opens; menu rows an extension adds to its
  own nodes are reachable from "…"
- Scene: shapes can be removed
- Scene: no internal words in the inspector
- Scene: every row's inspector has its actions as buttons (Focus, Select, Color…), from the same list as its "…" and
  right-click; groups, sections, components and measurements are never empty
- Scene: a color in the tree (a volume's, a density channel's) is changed there; a density channel is edited in its own
  inspector; the marks for an own look and a warning lead to what they are about
- Scene: a click on the picked row keeps it picked; Escape or a click beside the rows unpicks
- `representation.follow-look` resets a representation to the scene's look
- An extension's `node-menu` row can be on a group's, a section's or another row (`kinds`) and in the inspector's bar
  (`common`)
- The viewer starts faster: creating the plugin no longer fetches its code in about 20 steps, one after another
- A lens over the sequence band shows the residues under the pointer, unmodeled ones too, with each track's value; P
  pins it. Settings in the Sequence menu and inspector, `sequence.set-lens`
- Sequence tracks from the extensions, added in the Sequence menu: quality issues (PDBe), geometry issues, density fit
  and random coil index (RCSB), partial charge (SB NCBR), NtC class (DNATCO), the residues in the membrane (ANVIL). Each
  is offered where it applies and says at a residue what the 3D label says (the membrane has no line there). They follow
  the structure's model and frame: while frames play a track says which frame it shows, and is drawn again when they
  stop. One that could not be read has Retry in the Log
- The sequence band follows another model's secondary structure and another assembly's chains, and keeps what was
  changed in it (a track hidden, moved, sized, the zoom) when it is drawn again. What was changed is the structure's:
  there after another structure was shown, undone step by step, saved in a session; a second copy of an entry starts
  with it, then has its own
- Another entry loaded in place of one (its data updated) no longer takes the first one's selection, focus or highlight,
  and a measurement made on the first is not drawn or read on the second's atoms. In the same entry with other atoms (a
  file without some residues or hydrogens, another model or assembly) each stays on its own atoms, found by chain,
  residue and atom name, and among atoms of one name (an SDF's carbons, waters without numbers) by which of them it is;
  a water's O stays the O when hydrogens are added, and ligands and waters are found again between an entry's PDB and
  mmCIF files; a measurement whose atoms are not all there is not drawn and says which is missing. Two files of one id
  are one entry only where their sequences agree for the most part
- A residue whose author's number is not its place in the sequence is said with both, each named: "GLN 136 author · 43
  sequence" in the hover label, the sequence lens and the band's screen-reader words (was "GLN 136 label 43"), "GLN 136
  [43 sequence]" in Measure and Scene; a chain "A · C in the file"
- The sequence's ruler can count by the author's numbers: Numbers in the Sequence menu and inspector,
  `sequence.set-numbering`; an app's default `config.sequence.numbering` (`label`, as before). The lens and the ranges
  of helices and strands follow it
- In an address list a bare number or range after a chain's residues is of that chain (`B:120,248,273`; was an entity,
  dropped in silence), and a part that selects nothing is told ("B:248 selects nothing") in the answer of every command
  with a target, or in the Log for a run no person made
- A typed range (`A:100-102`) says which numbers it was read by where the two differ, and how to write the other
  (`label:C:100-102`), in the target field and in the command's answer; so does a chain whose letter is another chain's,
  or a chain only, in the file. `A 100–102`, with the long dash the rows show, reads as a range
- Choosing another assembly, cancelling a drag in a structure's source or closing the sequence band no longer clears the
  selection
- [5.x] PDBe quality report: each model of an NMR entry has its own issues, not the first one's; a model the report does
  not hold is grey and "Not in the report", not "No Issues"
- The confidence track and the 3D label say a pLDDT in one way ("92.3", "Very high"); a predicted complex has a track a
  chain
- [Breaking] `SequenceTrackProvider.layer` gives its data as a function of a residue (`values`, `ranges`), not a map of
  lists. Migration: `values: (at) => number | undefined`. New: `cell`, `applies`, `prepare`, `version`,
  `readsPositions`; `models.sequence.tracksOf(structure)`
- "Select residues in the membrane" is right for a structure that was moved
- DNATCO: a nucleotide's NtC class and confal score in the 3D label, once its track or view is used
- Move: ending it while it starts ends it
- A focus ends by Escape, its button, a click on nothing or a second click on it (`focus.leave`, `focus.toggle`), and
  the camera and the sequence band both go back to where they were before it, unless they were moved on purpose since
  (by you, a camera command, a load; a spin does not count); "Focus cleared · Restore" takes it back. The focused
  residue is marked in the band; a button beside the ruler shows the whole sequence while zoomed
- [Breaking] `canvas.click@interact` is bound to `focus.toggle` and `canvas.click-empty@interact` to `focus.leave` (were
  `focus.set`, `camera.reset`: a click on nothing resets the camera once nothing is focused). Migration: bind them as
  they were in `core.behavior.pointer-bindings`' `table`
- The camera's move to a focus is one Previous view goes back from
- A camera somebody placed (a story step's, a saved view, a focus, your own turn) stays as the picture changes: an
  animation's frame or a second load no longer frames everything. A first load and a scene replaced whole are framed as
  before. `Canvas3DAttribs.keepPlacedCamera`, on in Struct\*, off in the classic UI; `fits` on a camera reset says its
  view is the whole scene; `Canvas3D.isCameraPlaced`
- What you load out of view is brought into view; what a script or a page loads there leaves the camera, and its message
  says "out of view" with Frame (`outOfView` in the load's result)
- The wheel zooms out as far as the scene needs once something larger was loaded, also where the camera stayed, and what
  was loaded is not cut in depth
- Undo of a load that moved the camera takes the camera back, unless it was moved since; Redo likewise
- After a reload, or a session opened, a camera nobody had moved still frames what is loaded next
- `Camera.placements` counts the views set on purpose, by a person or by code; `runsOn` on a camera transition or reset
  keeps one that only runs on (a spin's frame) out of it
- A double click on what a click focuses keeps the focus: its second click is the first's by its place, whatever the
  camera brought under it; `config.events.doubleClickMs` is 500 (was 300)
- A story's step ends the focus; another assembly or model, or another structure shown, gives the sequence band its zoom
  back
- The camera's keys work after a click on the canvas
- A double click in Select mode and in the sequence band no longer says "Selection cleared"
- The camera's up and down keys are Page Up and Page Down (R and F are Reset camera and Frame, and did both at once);
  its letters no longer move it with ⌘ or Ctrl held. `config.camera.bindings` sets them
- Styles opened with a component or a representation picked act on it alone (they acted on its structure)
- The viewer can be used while its canvas is made: what needs the canvas waits for it. Without graphics the stage says
  why, with Retry, and the rest of the viewer works
- [Breaking] `StructViewer.view` removed. Migration: `await viewer.settle()`, then `plugin.views.value[0]`, or follow
  `plugin.canvas`
- [Breaking] `createStructViewer` resolves before its canvas is made, and no longer rejects without graphics. Migration:
  read `plugin.canvas`
- A MolViewSpec loaded without a canvas keeps its camera and canvas settings for one attached later
- `createStructCanvas` (`@molstar/struct-viewer/canvas`): a structure in an element with one call, no viewer UI
- A page's viewer reads from its own server, by a relative or a full address, `http:` included; a link, the page's URL
  and a scene file only under the page's folder
- `createStructUi` (`@molstar/struct-viewer/ui`): the viewer's Scene, Export and Selection panels, a selection's text
  field, its bar, the mode of a click and the status line in elements of your own page, with no viewer;
  `structUiOf(plugin)` gives the one a plugin has
- Scene in two places of a page: `core.scene.inspector` mounted, what is picked opens there and `core.tab.scene` is the
  rows (`examples/struct-notebook`). Preset and Styles open under their buttons (`view.open-commands` at a group or a
  command), and an Undo is in its toolbar (`core.scene-toolbar.undo`). On a phone what is picked or opened there comes
  into view
- A tab, card, page or band of your own whose view (or heading) throws is said in History and the Log, as a section's
  is; it was blank and silent
- `layout.start` takes a retired view's name (`state-tree`, `canvas`): it opens what took the view in
- The command menu whose code does not load says "The command menu could not load", with a Retry; it closed without a
  word
- `panel.show` at a section Scene has not is refused with the names there are
- Cancel of an assembly symmetry's fetch or a computed property's stops the request at once and is no failure; a
  cancelled image is not saved
- A load reads its files before it holds anything up: other edits, and Undo, run meanwhile. Scene lists it from the
  press on, with Cancel; one that fails stays there with why, Retry and Dismiss (`plugin.models.loads`). One pill says
  "Loading 1TQN" with its size and a ✕, and Home's Load is free for the next one meanwhile. Loads land in the order they
  were asked for; Undo stops one that is read when nothing was done since. The same for what a validation report,
  tunnels, an assembly's symmetry, a computed property or a color theme fetches
- [Breaking] An edit by code that names no structure (`load(); color('A', 'red')`, not awaited) waits for the loads the
  same code asked before it, and is refused (`struct.load.missed`) when one of them fails: it changed the structure that
  was there before. Migration: name the structure to change another
- An edit that names a structure being loaded (`structure: '1cbs'`, `/1cbs//A`) waits for that load, any command's; it
  was refused or read the scene without it
- A load's ✕ stays under the pointer until the load is over, in Scene and in the status line: what it builds shows in
  its row's place once it is there, and a press that comes just after (400 ms, a held Enter too) does nothing to what
  took the ✕'s place
- A task in the status line has two lines: "Loading 1JJ2", under it what it does ("Waiting for the server", "Downloading
  1.2 of 3.4 MB", "Building"); a long name is cut in its middle, whole in its tooltip. The ✕ of the message it ends in
  is where the task's was
- A download refused for its size names its file, not its whole address
- A load that is stopped leaves its row ("1JJ2 · stopped") while others load, so their ✕ stay under the pointer

- `script.run` right after a load waits for it; of two loads of one name, one stopped, an edit goes to the other
- [5.x] A saved state (`.molj`, `.molx`, an upload) has no `user:password@` of an address, in its cells, its steps or
  their texts: whoever has the file would have the password. The log says that one was left out: what needs it cannot be
  read when the state is opened. The open scene keeps its own
- A saved session holds no `user:password@` of an address, a text's included, and says when it left one out, and when
  one of its addresses has an access key or may hold a password, where its steps' stories are from included
- A session's component options and its steps' settings are checked as its look is; one that is wrong is not used, and a
  step's animation or camera that cannot be read is left out of that step, and said. `session.clear` puts back the
  options that a session brought
- Undo of a session or a MolViewSpec opened from an address, a file or a drop brings the scene back: it said that it
  undid the load before, and changed nothing. The story, the camera and the sequence's zoom come back with it, also when
  such a load fails or is stopped; a story that plays stops at Undo, at Redo and as another scene opens, and a step
  still being read is given up for them and for a load
- An open that fails no longer loses the scene there was when its server is away (v6 did before this branch too): a step
  holds the files of its scene in memory, so Undo, Redo and the rollback of a failed run ask no server.
  `maxCheckpointBytes` counts them, and a kept story with its pictures; what does not fit goes, the oldest first, and
  Undo names what it read again. What a restore could not read is tried again at the next Undo or Redo
- A file is shared between reads only when they are the same in all: address, body, headers, credentials, redirect rule
  and whose policy let it through. A document that names an address the page read with cookies was given those bytes (v6
  before this branch too); it now makes its own read
- A structure that is out of the scene and out of history leaves memory: the resolved targets held it, with its file
- Files told apart by their query alone (`get?id=1cbs`, `get?id=1crn`) have that in their name: of a query only what is
  known to name a file or an entry is shown, the rest as "…", and two still alike are numbered (`get?… (2)`)
- A save of an address with an access key names the parameter, never its value
- Undo past an opened `.mvsx` it no longer holds says to open the file again
- No message, issue, log entry or row has the password or the query of an address, whatever label it came from
- An address or an id whose structure was removed while its unit cell stayed loads it again, from the file that is
  there, instead of "loaded already"; one that is hidden is shown, and one that is shown is brought into view as Focus
  does when a person asks for it (`focus.behavior.loaded-already`; a script's or a page's call moves no camera)
- A session opened with parts missing says which and why, with Undo and Retry, instead of "Loaded …"
- `PluginStateSnapshotManager.keep()`: the list of snapshots kept, to put back later
- `ViewModel.restore(snapshot)` of `@molstar/seq-viewer`: a kept view shown again
- An address is shown by its file's name or its host (labels, tasks, messages, History; the engine's `Download` node
  without a `label` too): a password or a token in it no longer shows (`locationName`,
  `@molstar/core/util/location-name`)
- A stopped load says "Stopping…" at once; a command that ignores its stop is given up after 5 s, and no longer keeps
  `plugin.dispose()` from ending
- Settings offers Reset for a behavior only when the person changed it, not when the page or the viewer set it up
  (`BehaviorInfo.defaults`: the composition's under the host's, what `behavior.reset` goes back to)
- `data.load-files` opens gzipped files (`a.pdb.gz`, `.cif.gz`, `.star.gz`) as `data.load-url` does; a particle or
  volume text that is not its format says so, not "Could not find node"
- Streamed density: its row is there at once and says it is loading, other edits run meanwhile, and a region that fails
  says so with Retry (`volume.get-streaming` has `reading`, and `message` while the region before is still drawn); one
  hidden while it loads is read once shown; a redo and a story step read it as who turned it on
- A coloring under a part's own color offers Clear in its message, and the Scene inspector says it under Color
- A preset or a style is told once: what it runs inside ("Removed 'Ion'") is no message
- Preset, Styles, a structure's Source and Export in a reader's words: "Style a part" (was "Add style layer"), "Build
  as" (was "Hierarchy preset"); ids are as they were
- [Breaking] A view of an `export-section`, `export-output`, `selection-section`, `inspector-section`, `scene-row-part`
  or `scene-other-row` part gets a `StructPanelContext`, so that it works in a panel alone too: its `viewer` has
  `plugin`, `run`, `load`, `status` and `theme`, and the context no `shell` and no `pane`. Migration: such a section
  takes `badge`, `controls` and `xr` from your own code, opens a view by `view.open` in place of `shell.show`, and
  measures its own element in place of `pane`; type its view with `StructPanelContext`: `domView<StructViewContext>(…)`
  → `domView<StructPanelContext>(…)`
- A section of Selection (Measure, Move, Clipping, Superpose) whose feature is not composed is gone, in the viewer too
  (it was there, grey); a tab left out for want of its feature is no longer offered by `view.open`
- Undo in a page with panels of `createStructUi` ends at what the page made before the person's first step: it no longer
  removes the page's structure. `HistoryModel.forgetOldest`, `HistoryOrigin.pressed`
- A residue's bare name is a target where the structure has it (`HEM`, `A:10-20, ZN`), with no query language too
- An error's message no longer has code for a page's maker (`addWords`, a feature to import): it is the run's `hint`
- A file that asks about unknown hosts where nobody can answer (`createStructCanvas`, a plugin with no viewer) fails at
  once with how to allow them; it waited for ever
- A track the sequence band could not read is said under the band, with Retry; `models.sequence.leftOut`
- Security: a particle pack named by address in a session or a document is read through the read policy; a stranger's
  session made the page ask any host for it. `AssetManager.openRequests` (optional): single range and HEAD requests, for
  a reader with ranges of its own
- A session with a story and an empty scene lists its steps; they said "No steps"
- Security: a run in a group, or given the `signal` of the run or the group it is part of, has no more rights than that
  one: a command link can no longer reach an unsafe command through one that composes others so, and an `origin` given
  to a run in a group counts. A run given another signal, or none, is your page's own: hand on the signal
- A `command` event says what made the run (`by`: a press or a behavior) and the run it is part of (`within`);
  `pressed: true` marks a press of your own. A group that a press made is told once, by its title (`group`)
- `export.image` in the viewer's and a panel's spec: the size, crop, format and name the Image section starts at
- `createStructCanvas` takes the color behind its element as its background, see-through layers blended; `background`
  sets another, or `'transparent'`
- `background` on the viewer (`viewerSpec`, the host's options, `<struct-viewer background background-dark>`, the URL):
  what is behind the structure, one color or `{ light, dark }`; a color of the page's own (`var(--page)`) is followed.
  `setTheme`, and `readBackground` of `createStructCanvas`, read it again after a style sheet changed
- [Breaking] `StructHostOptions.backgroundColor` removed. Migration: `background`
- [Breaking] The parts' callbacks (`ToolbarPart`, `RailItemPart`, `StageTopPart`) get a `StructViewHost`, as views do.
  Migration: `viewer.badge`, `viewer.controls` and `viewer.load` for what was read of the spec, the shell and the host.
  Neither has `places` and `editors` any more. Migration: a part of your own in `viewerSpec.add`
- [Breaking] What the viewer is made of is off `@molstar/struct-viewer`: `StructStage`, `bindStage`, `toolbarGroups`,
  `storyBarShown`, `StagePanes`, `statusBridge`, `viewerExtension`, `ViewCommandHost`, `composePlaces`, `resolvePlaces`,
  `layoutStore`, `menuRows`, `placeEntries`, `partIdsOf`, `panelState`, `loadSequenceBand`, `loadSnapshotsPanel`,
  `loadSelectionPanel`, `loadStoryCard`, `loadCommandMenu`. Migration: in a test, `@molstar/struct-viewer/testing`; in
  an app, `createStructViewer`
- A page that loads something opens the viewer on Scene, not on Home's "Load structure" (embedded: behind its button);
  `layout.start` still wins and works over loaded content too
- The page moves the sidebar: `view` and `panelWidth` (options), `view` and `panel-width` (`<struct-viewer>`, the URL),
  `show(view)`, `shown` and `setPanel({ panel, width })` on the host handle
- What an app sets of the look (`--msui-font-*`, `--msui-radius-*`, the sizes) reaches what is over the canvas: a theme
  inside another no longer sets them again. The sequence's corners follow `--msui-radius-lg` (`SeqTokens.radius`)
- `setTheme` on the viewer's host handle, for a page that turns light or dark; not kept as the person's own choice
- The axes and the canvas's scale are lighter on a dark background in the viewer and its images too; a color you set for
  them is kept
- The scene model's `node`, `children`, `facts` and `group` give the same state for the same question while the node is
  there: no `useMemo` in React
- UI: a view keeps its scroll while another tab is in front of it; a hidden view's buttons follow nothing (`heard`); a
  view shown again does not go back to a section, a step or a log entry it was asked for before (`onAsked`)
- UI: the button that brings the panels back sits at the content's corner, below a band, and the stage's top line ends
  before it (`StageInsets.topRight`)
- [Breaking] UI: `color-scheme` is set only on an element with `data-msui-theme`, no longer on the page's `:root`.
  Migration: a full-page app puts the theme on its `<html>`
- Ten example projects of embedding Struct\* (`examples/struct-canvas`, `struct-in-page`, `struct-less-tabs`,
  `struct-react-panel`, `struct-own-look`, `struct-parts`, `struct-panel`, `struct-mutants`, `struct-notebook`,
  `struct-density`), run in Storybook under Embedding and quoted by the docs' new page
- `plugin.value('density', 'isovalue')`: one value of the scene by a name (`color`, `opacity`, `visible`, `colorBy`,
  `style` too), for a slider or an input of your own; `ui.control(value, element)` draws the viewer's control for it
  (`examples/struct-density`)
- A command that writes params fails, and puts back what was there, when the cell cannot be made of them
  (`volume.set-representation` to a direct volume with no canvas said "set"); `updateCellParams` of the extension kit is
  the checked one, `updateCellParamsChecked` is gone
- A page's own rules for bare elements (`button { … }`, `input { … }`) no longer change the controls of the viewers' UI
- An edit after a picture that failed to draw is kept: any cell in error made every later command say it was done and
  put the scene back
- A command that made something fail without noticing fails and names it, with all it did put back (it said "done")
- A row, an eye or a value dragged as a story goes to its next step, or as a session opens, changes nothing there
- A page's `div { … }`, `span { … }` and `* { … }` (line height, margins, paddings, `box-sizing`) and its inherited text
  styles no longer bend the rows of the viewers' UI
- Core state: a cell in error before a `State.transaction` is no reason to revert it, nor is one mended or removed in
  it; `onReverted` tells which cells one was reverted for
- A representation preset keeps its other components when one cannot be made (the whole preset was taken back)
- [5.x] Core state: a stopped update or transaction that is reverted leaves no cell "Aborted"
- [5.x] Selecting by a component's type (`ligand`, `isNonStandard`) no longer throws for a residue that the file's
  `chem_comp` leaves out: its type is told from its name, as without `chem_comp`
- [5.x] A `State.transaction` that made nothing leaves no undo step ("Add Selection" of an empty selection)
- Core state: a snapshot that gives a node other tags and the same params gives them to its cell (a story's step was
  found by the names of the step before)
- A part of the viewer is added next to another (`viewerSpec.add`, `after` or `before` its id), and a `viewerSpec` may
  give only what it changes: a field left out is the default's
- `viewerSpec.overrides` reaches what is smaller than a part: an action (once for every menu, button and key that offers
  it), the pieces over the canvas (empty mark, hover label, status, selection bar, playback, legends, scale, the hosts'
  question), the sections of Selection and Export, the inspector's controls
- A part of the viewer left out takes every control that led to it
- Show legend on a representation shows its legend alone, and hiding it leaves no other behind
- A row of the empty canvas's menu (`canvas-menu`); a menu row may `run` your own code
- UI: `SectionList` needs three members of the shell only (`SectionSource`), so it works without one
- UI: a command says where it leads (`CommandDefinition.offers`), an action that leads nowhere is not drawn;
  `Stage.hoverLabel` replaces the hover label
- [Breaking] What a page passes to the viewer (the spec, the options, the loads, the arguments of `setPanel`, `show`,
  `load`) is checked as it is given: an unknown name or value is refused with the nearest one, and so is a field that
  does nothing where it is (`controls` with `embedded`). Migration: take out what the message names
- A host's or an extension's callback that throws (`when`, `run`, a view) takes nothing else down: the Log names it, the
  error is in the console
- `when` of a part or an action takes `true`, `false`, a state, or a function that gives one, in every place
- A theme the person picks is kept, also when the page shows it already
- `<struct-viewer>`: `theme` or `panel-width` taken away gives the default again
- [Breaking] `viewerSpec.overrides` is typed by the parts' ids (`StructParts`): an unknown id or field no longer
  compiles. Migration: fix it; for an extension's part, add its id with `declare module '@molstar/struct-viewer'`
- [Breaking] A part's view no longer gets the shell, the stage or the layout (`StructViewContext`). Migration: use
  `ctx.compact` for `ctx.shell.mode`, `ctx.viewer.run('view.open-commands', …)` for `ctx.viewer.menu.open(…)`, and the
  `view.*` commands to move panels
- [Breaking] `CardPart.persistent` and `CardPart.widthPx` removed; they did nothing. Migration: delete them
- [Breaking] `@molstar/struct-plugin` and `@molstar/struct-viewer` export named entries only, no other subpath.
  Migration: import from the root first; then, in an extension, from `@molstar/struct-plugin/extension`
  (`StructEngineContext`, `propertiesNodeOf`, `updateCellParams`, `ensureLookNames`, …) or `/image-frame` (`drawnCrop`,
  `autoRegion`, …); `ExportableEngineAnimations` from `/animations`; `browserPorts` from
  `@molstar/struct-viewer/browser-ports`; the views' loaders from `@molstar/struct-viewer/testing`
- An embedded viewer leaves the page's focus alone (`viewerSpec.autofocus`), stays in a container without a position and
  says when one has no size
- What a composed extension adds (load actions, presets, keywords, settings, formats) is read; a format of an unknown
  category is refused
- The scale bar is part of the page (`ScaleBar`, `StructScale`), sharp, in the theme's colors and placed where a host
  wants it; images keep the canvas's
- The stage's bottom row (axes, scale, selection bar, toolbar) is level, its bars one height; the axes a little shorter,
  in images too
- [Breaking] `viewerSpec.bottomRow.reservePx` removed. Migration: delete it; `bottomRow.scale: false` turns the scale
  off
- A press shows before its work starts (`createStructPlugin`'s `painted` port, in `domPorts()`)
- Undo, redo and the rollback of a failed run read again what a run let a structure read: a structure loaded from an
  address its own files may not name came back empty. What could not be read is said (`struct.history.not-restored`, the
  answer's `notRestored`)
- Undo goes past a second `.mvsx`: an archive's files are held while a step that can be undone or redone names them
- A failed or stopped script, group or gesture gives back the selection it changed
- `StructCommand.before`: a command's reads before it waits for its turn, asked only of a run that is allowed;
  `unchanged` answers a run that would change nothing
- A stop ends what a load, a MolViewSpec, an undo or a disposed plugin reads, at once and with no error in the Log: the
  next run no longer waits for a server that does not answer
- An undo while a slower run is under way is no longer reported as that run's change (`struct.command.effect`)

- Scene: Density, Unit cell, Membrane and Assembly symmetry turn on with one press of their eye, say what they are doing
  from the press, turn back when pressed again, and say why when they fail. Off hides them and keeps their look; Remove
  is in "…"
- Scene: a shown membrane or symmetry is one row, with all of its options
- Showing or hiding density, a unit cell, a membrane or symmetry axes no longer moves the camera (the classic UI too)
- An extension's Scene row (`SceneOtherRowPart`) can say what it does (`about`), what its eye is doing (`eye.working`)
  and which node it stands for (`node`); its stub can have its eye and its `opens`
- `anvil.hide` and `assembly-symmetry.hide` hide what is drawn; `anvil.remove` and `assembly-symmetry.remove` remove it.
  `anvil.compute` computes a membrane without showing it
- Home, Scene, Selection, Export, Snapshots and Animation show their work on the button pressed and take no second press
- Home: files picked or dropped while others open wait their turn, each shown with its own Cancel
- Scene: a density or a node's settings that could not be read say why, with Retry, instead of "Loading…" for ever
- [Breaking] The State tree is a toggle in Scene's toolbar, in the place of Scene's rows, and no longer a tab of the
  rail; what is picked is carried both ways, Back returns to the row it was opened from. Kept layouts and
  `view.open { view: 'state-tree' }` are read as before. Migration: to leave it out, override
  `'core.scene-toolbar.state-tree': null` (was `'core.tab.state-tree': null`, still read, with a warning); take
  `core.tab.state-tree` out of a `tabs` list
- Scene: an entry whose density could not be asked for keeps its Density row, with the reason and Retry
- The story's audio bar and an extension's row draw their icon where it changes (its name was shown as text)
- The canvas and Scene say what is loading ("Loading 1TQN…") instead of "Nothing loaded"
- Files being opened show at once; one that cannot be read says so
- A part of the viewer that could not load says so with Retry, everywhere
- Saving a session and exporting models show no Cancel: it stopped nothing
- The focus stays, drawn, after a MolViewSpec document is loaded over the same structure (it was lost and could not be
  set again)
- Scene: a density channel names its service ("PDBe"), the address its tip
- The canvas's menu is about what is under the pointer: a volume, a shape and a particle list have their own (Hide,
  Select, Add representation, Move…, Clip…, Remove), a bond its atoms', and nothing the canvas's by focus, selection and
  mode. The rows that matter come first, with their keys; what cannot apply is not there
- The sequence band has a menu: a residue's, or the sequence's with Show the whole sequence (`sequence.fit`)
- The menu key and Shift+F10 open the canvas's and the band's menu
- A press held on touch opens the menu only: its release no longer focuses or selects what is under it
- A press outside a menu closes it and does nothing else on the canvas and the sequence band: the focus, the selection
  and the camera stay
- A menu closes when what it is about is removed or replaced
- A target in a structure that is gone is refused; Make a component made an empty one in another structure
- Select mode has a key, V on the canvas (`selection.set-mode` with no `mode`: the other one), a button in the selection
  bar while something is selected, and says what a click does; the folded toolbar shows it
- A press that changed nothing says why in the status line ("No earlier camera"); a click on nothing does not
- What the canvas's menu is about stays highlighted while it is open, in the picture and the sequence band; its title is
  short ("HOH 333 · Chain A")
- Copy address of what was picked on the canvas works (it emptied the clipboard), and names one copy of an assembly:
  `A (ASM-2):12`, an address every command reads (`plugin.targets.addressOf`; `nameOf` for the short name)
- A selected volume cell, shape or particle has Remove from selection in its menu
- `mountCanvasMenus(plugin, element)` (`@molstar/struct-viewer/ui`): the canvas's menus over `createStructCanvas`
- A place for rows of the band's menu, `sequence-menu`
- [Breaking] `scene.pick` answers a volume, a shape or a particle list with its `part` and `kind` and no `target` (was
  `null`), and a bond with its atoms. Migration: check `pick.target` before you read it (`ScenePick` is `PickedAtoms` or
  `PickedPart`)
- [Breaking] A menu row's id may be new (`core.atom.hide`, `core.canvas.mode`, …), and Clear selection is in the
  canvas's menu only with a selection. Migration: none, unless you read the menus' rows by position
- [Breaking] Animation is a button in Scene's toolbar and shows in the inspector's place, no longer a tab of the rail;
  while something plays the button says what. Kept layouts, `view.open { view: 'animation' }` and links are read as
  before. Migration: to leave it out, override `'core.scene-toolbar.animation': null` (was `'core.tab.animation': null`,
  still read, with a warning); to keep a tab, add a `rail-tab` part with the exported `AnimationView`
- Wiggle, in Animation, can be of a structure or a component (Of), and Stop ends it, the panel's and the canvas's; it
  goes on beside a camera's spin, and takes also what a representation, v5's controls or a session wiggle by.
  `plugin.models.looks.wiggles` says whether anything wiggles
- The sequence eases to a focus and back with the camera (it jumped), a cut under reduced motion. `MotionPart` of
  `@molstar/seq-viewer/headless` (the spec's `motion`) gives a headless Seq\* viewer its jumps' motion without stories,
  and `viewer.hostReducedMotion` a host's own setting
- A motion of Seq\* waits for a page held up by other work; it ran its time out unseen
- The icons of a menu's rows are as far from its side as the keys at the rows' ends
- [Breaking] A status message is one line, cut where it ends; the whole of it is its tip and in the log. `lines` of
  `StatusLine` and `StatusPill` is removed. Migration: drop it
- The canvas toolbar has a Stop while an animation plays (`core.toolbar.stop`, leave it out by `overrides`), drawn as a
  filled square
- A component or structure a command is about is named in the command menu and in History ("Polymer"), not by its ref
- The command menu leaves out a field that does nothing with the values chosen (a param's `hideIf`): Wiggle's Amplitude
  shows for Uncertainty only
- Animation: Unwind assembly lists the structures loaded since the panel was opened; Play and Stop stay in sight
- Inspectors: what is changed most is on top. Density's levels stand over its region and detail, with one σ / abs
  switch; the focus's options, a switch for its surroundings, and how they are drawn in one fold
- Home always has its first line ("Nothing loaded" and the first step, or what is loading), so its form never moves
- A measurement or a focus you make is brought into view in Scene
- The measure tool marks what is picked so far
- Colors in forms, lists and overrides read by name or hex (`white`, `#e15759`) in place of "255, 255, 255"
- On a phone, More has the rail's items (Theme), and no key is hinted
- Molecular and Gaussian surface have icons of their own
- A session saved while the camera moves keeps the view it comes to; one opened during a focus sets its camera (the
  focus's stayed)
- `@molstar/struct-viewer/story`: a story told by a page of your own, without the viewer: `StoryPlaybackBar`,
  `storyPlayback`, `NarrationBar`, `followReducedMotion`. The steps may end instead of going round (`wrap: false`, also
  `viewerSpec.playback.wrap`), the buttons be a finger's (`size: 'lg'`)
- `createMarkdownHost(plugin, { images: 'policy' })`: a description's pictures from the web are shown where the read
  policy gives them, else a link with why; an `.mvsx`'s own pictures always show (they were asked of the page's server).
  They are read as they come near the view and go with their text, within `config.markdown.maxImageBytes`,
  `maxImagePixels` and `images`; a drawing opened in a tab has no origin of the page's, and one that would draw more
  than a page can (`<use>` in `<use>`) is not shown.
- What a document names (structures, pictures, sounds) is asked for with no referrer; `referrerPolicy` in
  `AssetManager.ResolveOptions` and `fetchData`
- A story's step no longer moves the story on by its own load (`next-snapshot`, `play-snapshots` in
  `molstar_on_load_markdown_commands`): it aborted the load, or never ended; the rest of its commands run once the load
  is over
- `plugin.models.snapshots.title`: the story's name, as its document says it; `picture(src)`: a description's picture
- `data.load-mvs` answers the document as it came (`file()`), for a Download
- A MolViewSpec story whose first step has no data shows its steps and text (they stayed empty), and the first step's
  on-load commands run, its sound ready and paused (`audio.open`)
- `models.snapshots.coming`: a story's name and texts while its first scene is still read; `missing`: what of the step
  shown could not be read or made, and why
- `models.snapshots.asked`: the step asked for while its scene is read. The Story panel and the playback bar show its
  text and place at once
- A link in a story's text that names nodes of its MolViewSpec file (`!highlight-refs=lipids&focus-refs=lipids`) lights
  and frames them; it was muted, and one with both lit nothing. `plugin.models.snapshots.placesOf(name)`: the structures
  and components such a name means
- Two steps of a story under one key are both reached: the later one is `<key>-2`
- A MolViewSpec file without a scene or steps is refused as that, not with an error of the code
- `data.load-mvs`: `partial` shows what there is when a file cannot be read (each said in `issues`); without it such a
  load fails whole, as before; `background` is the color of the steps that name none
- `audio.seek`: moves the narration. One that the browser does not play before a press is paused, not failed
- `createStructCanvas`: `keys` and `name`, the picture turned by keys and named, as `mount`'s
- Swatches in a description have their look outside the viewer too
- `canvas.set-shown-look`: a reader's own background and effects (illumination, shadow, outline, …) over what a scene or
  a story's step says: not saved, kept from step to step, in an export; `null` takes an item back
- `StoryPluginSpec` of `@molstar/struct-plugin/story`: the plugin of a page that tells a story, without selection and
  focus: a click on an atom changes nothing. A `focus-refs` or `action=focus` link moves the camera there

## UI

- `Markdown` `size="lg"`: links in a page's text are underlined
- `Markdown`: an address on the web written as it is (`https://…`) is a link; a link whose words are others says its
  whole address in its tooltip. In a story's text a link to `http://…` opens too
- `CommandMenu` `rowsOf`: the rows of a text that is itself something to act on, first in the list
- `ViewNote`: what stands in the way of a control's effect, under it, with the action that takes it away
- An unknown command id names the nearest one; `CommandManagerOptions.unknown` gives an app's own words
- Status line: a message's actions (Undo, Retry) stand on its first line's middle, level with its text and its ✕
- A command's run is listed from the press with its values (`CommandRun.args`, `loading`, `cancellable`);
  `CommandManager.activity` gives an action's run; with `painted`, a press shows before its work starts
- An edit written over by something else before it is let go is sent again at its release (`Transactions`)
- `Transactions.drop`: edits of what is no longer there end with nothing put back
- Every press is answered in the next frame: buttons, menus, toolbars, footers and switches show their work (a spinner
  only when it lasts) and why it failed (an action's `busy`, `progress`, `failed`; `Pending.action`)
- A switch or an eye shows what was asked at once, turns back when pressed again and is put back when it fails
  (`Transactions.action`); an edit on its way can be stopped (`send`'s `signal`)
- Actions with words look like buttons at rest, in every place
- `ContentState`, `ViewContent` and `LazyPart` say loading, empty and failed (with Retry) in one way
- `ActionBar`: a few actions as buttons, the rest in "…"; `ColorButton`: a color edited in place
- Keys keep working after the focused element is removed
- `StageToolbar`: `foldedIcon` may be a state
- The compact bar's More holds the rail's items; `PinnedHeader` stands a block apart from its body; a key's hint is
  hidden where the only pointer is a finger
- A message over the stage has the toolbar's surface, a scale bar a halo of the canvas's color: read over any picture
- A scroll bar never lies over what it scrolls: a `PinnedHeader`'s body keeps its room for it
- The command menu gives a category one heading inside a group, however its commands are listed
- `ViewSplit`: `alone`, a state: the part above has all the room
- A lazy view whose code a deploy took away since the page was opened says that the page was updated, with the page's
  Reload in the Retry's place, both where nothing tells which it is (`loadModule` of `@molstar/core/util/load-module`;
  `LoadOnce.isGone`; `setPageReload`: what Reload does, none offered until the app gives it)
- `Markdown`: a picture that is a link (`[![Hook](hook.jpg)](!focus-refs=hook)`) is shown as one; its source was, as
  text
- `Markdown`: a paragraph is read as one text (emphasis over two lines showed its stars), a line ending in two spaces or
  a backslash breaks, a star beside a space is a star; `size="lg"`, a page's text; an image is asked for as it comes
  into view, without the page's address, and one the host cannot give is a link with why and the host it leads to
- `Markdown`: a text made to be slow (a run of spaces in a line, thousands of `[`) is read in a time as its length; a
  host's image may be read as it comes near the view (`{ read(signal) }`)
- `PlaybackBar`: `wrap={false}` (Previous and Next off at the ends, with why) and `size="lg"` (44 px buttons)
- MolViewSpec: a structure colored by a volume or another structure (`molstar_color_theme_name`: `external-volume`,
  `external-structure`) is; it was drawn in the default colors
- `Markdown`: a text of many `[` before one `](` without an end is read in a time as its length
- `Popover`: takes the focus itself while nothing in it can (its content is still loading)
- `@molstar/ui/dom`: the document's listeners and the announcer's regions go with the last root
- `PlaybackBar`: with the steps' titles, Previous and Next say the one they go to ("Next: The pocket", tooltip and name;
  `labels.nextStep`, `previousStep`)
- `PlaybackBar`: the position is as quiet as the buttons beside it, a chevron says that it opens the steps
- A control on a popover is a shade above it (a button had the popover's own color)
- `PlaybackBar`: the animation's button shows a play sign whenever a press starts it or goes on (in a circle beside the
  steps' own), the turned arrow only at its end
- The announcer's hidden region no longer makes a page of the screen's height scroll by a pixel
- The type scale has `--msui-text-xl` (20/28)

## Seq\*

- `mountSequence(element, letters | spec)` of `@molstar/seq-viewer/mount-sequence`: a sequence in one call
- Clearing a host's focus returns the view to where it was (`focus.cleared`: `back`, `fit`, `keep`)
- A button shows the whole sequence while zoomed (`ui.fitControl`; `mountNavigator`'s `fitControl`)
- [Breaking] `HostSide.onFocus` may pass `null` (the focus cleared). Migration: handle `null` if you type the callback
- [Breaking] `HostSide.pick` gets `null` for a click on nothing (with `clicks: 'pick'`), which no longer clears Seq\*'s
  own selection. Migration: clear the host's selection on `null`; it comes back through `onSelect`
- [Breaking] `density.letterMinPx` and `density.dotMinPx` removed; they did nothing. Migration: delete them
- Lenses (`createLenses`): small viewers over another's data, following the pointer (`lensPopover`) or in the page
  (`lensIn`), any number pinned (P); off by default. `SeqViewerSpec.over`: a second viewer over one document
- `viewer.setRulerNumbering(id)`: the rulers that name no numbering count by one of their sequence's own (an author's
  numbers), without an edit of the spec; the lenses and `renderSvg` too
- A ruler over a `segments` numbering draws every round number across a jump on a long sequence (over 4,096 positions)
- `values`: a column with what each track says at the current position, in the application's own words; the hover card
  says the same
- Error messages give what was written and the nearest name that fits (`colour` is not a param it has: did you mean
  `color`?); `load` says why a spec is refused, and a view that is not in the spec is an issue
- [Breaking] A host link that ends (`linkHost`, `linkStructure`) no longer sends `select(null)`: the selection stays the
  host's, and Seq\*'s own stays lit too. Migration: clear them yourself after the disposer if they should go. `onSelect`
  may tell the selection at once
- `SeqViewer.update(root)`: a new version of the spec shown, the view, zoom and legends kept (`load` starts anew);
  `SeqPatchOptions` checks the edits a host puts on it itself
- Data in memory is drawn in the frame that shows it, in a view, a lens and a pin (`RegionRead.now`, `inMemory`,
  `readWithNow(source, now)`); a track read for longer than a moment says "Loading"; the hover card names the letter at
  any zoom, the hovered chain's own (it could say another chain's), none for a molecule
- Fixed the ruler, letters and hover past a circular origin, and header menus after a failed load
