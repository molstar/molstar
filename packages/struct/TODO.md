# Struct\*: open items

- **Run ids in `plugin.events.command`** (HOVER, slice-1): a group's inner runs report their own run ids until
  `@molstar/ui`'s `CommandRun` has a parent link (slice-2).
- **Tasks and `@molstar/ui`'s runs** (CMD, slice-1): `models.tasks` takes parent and children from the runner's frames,
  so it needs no ui link; a task's Cancel finds its ui run as the newest of its command not yet a task's. A `runner` id
  (or the parent link) on ui's `CommandRun` would replace that lookup (slice-2, with the run-parent link).
- **Keys in `@molstar/ui`'s keymap** (CMD, slice-1): the plugin's keys are `core.behavior.keys`; ui's `Keymap`,
  `KeysModel` and the menu rows' caps still read a command's one `shortcut` and their own layers. The viewer feeds ui
  the plugin's keymap (`models.keys`), or ui takes several keys per command (slice-2).
- **`@molstar/ui`'s `LogEntry` gains `code`, `context`, `action`, `count`**: then the plugin's extras map goes
  (slice-2).
- **The app's extension stubs say what they take**: 41 of their 43 commands declare no `params` (nor the `when` of the
  loaded one), so the first pick waits for the part before it asks, one that cannot run says so only then, and the
  catalogue tells them `unloaded`. Each part's params move beside its stub; `apps/struct-viewer/src/_test/stubs.test.ts`
  names the parts left.
- **`struct.command.confirm-required`** back in the catalog once a destructive command raises it.
- **A component moved apart is not rigid with its structure** (v5's order): its matrix `C` acts after the structure's
  `S`, about a center in the scene as it was then, so a component turned in place flies off once the structure is moved
  (it is drawn at `C S x`; rigid is `S C x`). Steps: (1) the component's cell holds its matrix in the structure's own
  frame and says so (a param beside `transform`, `frame: 'parent'`); (2) `TransformStructureConformation.apply` with it
  conjugates by the structure's placement, `S C S⁻¹`, `S` from the root's transform cells, handed down with the
  structure (the coordinate system holds only the last operator: check), and runs again when `S` changes, as it does by
  its input; (3) `placementOfNode`, `writePlacement`, the pose and the handles work in that frame, `move.pose`'s matrix
  with them; (4) a component's `transform` of a MolViewSpec document stays in the scene's frame, as the format's other
  readers have it. 5.x states and sessions: a cell without the param keeps today's order, so they look the same, and
  only a component moved from then on is rigid; changing the default instead would move every saved component under a
  moved structure. A state with the param opened in 5.x draws the component elsewhere when its structure is moved.
- **A shape turned about its centroid** (`TransformShapeProvider`'s `components`) reads as not turned in `move.pose`.
- **Per-args `coalesce` keys** (`representation.update`: one undo step per ref and path).
- **Selection followups (SEL)**: EC-277 (off-frame resolution with a task) and EC-272 (naming the extension); the focus
  surroundings drawn; a dev-mode assertion that the engine's selection matches the model; faster slow keywords (ligand,
  backbone, sidechain: precomputed per-residue flags need an engine change); ambiguity's `allowed` at the outcome's top
  level (a `CommandRefusal` field in ui).
- **The engine's selection and focus managers take another entry's atoms** (`StructureSelectionManager`,
  `StructureFocusManager`: remapped by unit id and atom index alone); left as it is for 5.x's users, the plugin writes
  its own over it (`sameStructure`).
- **Behaviors followups (BEHAVIORS-CODE)**: EC-390 for keys (a key naming a command the composition lacks) with
  `core.behavior.keys`; the code mocks' `config.scene.switch.focus`, `properties.autoAttach` and
  `config.persist.restore.enabled` removed, `plugin.behaviors`'s `reset` worded as the person's layer forgotten,
  `@molstar/ui`'s group `scope` (the mock lane).
- **Canvas followups (CANVAS)**: an image waits for a lost context's restore (its wait a config key again then); the
  device's backend, power preference, XR, frame-rate cap and drawing while hidden applied by the viewer; animations as
  providers on the clock port (the animation slice); streaming the crop and the PNG rows (the export's peak is about 3.1
  frames, `peakBytes`); the PNG encoder (`features/export/png.ts`) is generic: a candidate for `@molstar/core` with a
  test; the 4V6X fixture for the heavy export bounds (`data/large/4v6x.bcif`, `node scripts/fetch-large-fixtures.mjs`);
  an `.hdr` file picked as light or background, kept in a session and opened again, was tried in Chrome on WebGPU alone;
  a tile edge off the occlusion's 4×4 dither and quarter-depth lattice (8 px at its default half resolution) may differ
  where occlusion tiles: the grid could keep its edges on that lattice (the image pass; untested, as the cases' sizes
  are on it already); a MolViewSpec story loaded while no canvas is attached sets what it says nothing of in the look
  (the light, the exposure) to the defaults, where one that is attached keeps it.
- **An image in tiles differs from the whole one now and then on CI's native GL** (`features/export/_test/`
  `image-gl.test.ts`): in 3 of some 45 runs (1CBS once, 27 pixels in a line for a limit of 16; the horizontal gradient
  twice, 439 and 731 for 262), the same code passing before and after. Not seen on Dawn or on a Windows machine, where
  the images are the same in every run. The cause is unknown, a seam in an exported image not ruled out. A failure says
  where the pixels are, whether they stay with both drawn again, which of the two changed, and the processor
  (`image-cases.ts`): read it before a limit is raised.
- **Hover and events followups (HOVER)**: `plugin.events.session` and `.snapshot` emitted by their areas; `models.drag`
  and `models.input` (the drag in progress, the modifiers held); a particle's hover (`HoverState.particle`,
  `particleLine`); the engine's rxjs on the hover path (the rxjs lane); the code mocks' `HoverState.lines`,
  `LabelProvider.core`, `LabelContext.loci`, `HighlightMark` and `registerHover` (the mock lane).
- **Volume streaming's in-flight abort** (ENGINE2, for the author): reachable only by a direct `unregister` or
  `dispose`; off and undo wait behind the read in the engine's state queue, and the engine's dispose does not unregister
  data-tree behaviors. A cancellable state update or data-tree disposal would be an engine change.
- **`check:workspace` in a fresh worktree** (slice-2's FIX): `registry-compare` and `composition-check` read built
  `lib/` (`plugin/core/lib/default-spec.js`, `extensions/backgrounds/lib/images/cells.jpg`); a build step in the check
  or a source mode for both is a decision.
- **Loading followups (DATA)**: the engine's other hierarchy presets (unit cell, supercell, crystal contacts) at load; a
  load's `label` names the data cell, not the structure; AlphaFold DB by its API (the `afdb` template is pinned to
  `F1-model_v4`: a new version or fragment does not load); the MolViewSpec runtime's own chunk pulls shared modules'
  exports into the minimal entry (esbuild's splitting, about 4.5 kB gzipped: the minimal +127.7 kB with HOVER, over a
  +120 kB bound); a lazy part's formats marked `loaded` by the extension host (`FormatRegistry.markLoaded`).
- **Tools followups (TOOLS)**: a failed cell's retry (`state.update { force: true }`) removes and adds the cell back in
  one transient tree, since the builder's `setParams` skips equal params: a `retry(ref)` on `StateBuilder` would be the
  engine's own (an engine change, the author's word); the cut math (`placeCut`, `reshape`, twist) is Struct\*'s own: it
  belongs in `@molstar/core/util/clip` (ask before changing a public API); a cut's drawing (`clipping.show-cut`) is a
  `shape` node in the scene (the shape kind has no tags to skip it by); `move.start` takes `volume` and `particles`
  nodes whose `*.transform` commands the volume and particles features bring; `superposition.by-database` is unproven on
  a positive path (no example file has a SIFTS mapping); after `history.undo` of `component.rename` the scene node's
  label stays stale (found by the state tree's tests, the scene's). +120 kB bound).
- **Extension host followups (EXTHOST)**: a MolViewSpec runtime extension through the registrar (the runtime has no
  registry of its own); `settings`, `labels`, `presets` and `loadActions` of a lazy or mounted extension (read once at
  creation: `struct.extension.not-applied`): the rule, slice 2: a lazy extension declares its settings area and label
  sources in its stub, or the composition refuses those parts on it; a menu model's field formats rebuilt when a part is
  removed (`MenuHost.remove` raises `version`, `onPart` is told only of additions); a mounted stub's generated prefixes
  (declared only at creation); the code mocks' `owns` (the stub's `formats` and `session` in the code) and the stub
  commands' `params` and `effect`.
- **Places, the rest (EXTHOST)**: lazy viewer parts past Scene's other rows (stub places for the other kinds); the shell
  wired to the places model's `open`, `close`, `active`, `grouped`.
- **A particle list can't be renamed** (PARTICLES, 2026-11-27): the engine's list cell has no label param; a rename
  needs one there first.
- **Automatic Detail of a list that is open**: a particle pack opens with it, but no command shows a list that way later
  (its layers removed, or changed one by one). The engine has it as an action, `ShowParticleDetail`
  (`packages/engine/core/src/state/formats/particles/detail.ts`).
- **`LazyStructExtension.preload` not built** (EXTHOST removed the unused field from the code; the design keeps it as a
  configuration item): load after `ready`, idle.
- **`selection.set-granularity`'s other gestures** with the toolbar's level sets (FIX-B: `select` only now).
- **A root-only probe outside the package's program** (PUBLIC's review): `src/_test/api-root.ts` is checked inside the
  plugin's own project, where `/default`'s augmentations are in scope; a project of its own (`tsconfig.probe.json`,
  `noEmit`, referenced from the root `tsconfig.json`) would catch a root-only host needing a default-only name.
- **A loop override while viewing** (`snapshot.set-loop`, the playback bar's loop toggle; the author, 2026-11-26: "maybe
  can add it later").
- **The playback bar's host pieces live in the Storybook** (SCRUB2): `viewerSpec.playback.*` (`PlaybackOptions`: place,
  keepClip, expanded), `playbackPlace`, `playbackFold` (`layout.playback.expanded` through `settings.set`),
  `storyPlayback` and the reduced-motion follow (`setAutoplay`) are in
  `storybook/src/_stories/support/story-playback.tsx` until the viewer's spec; SHELL (slice-2) moves them into
  `@molstar/struct-viewer`.
- **Focus: dim the rest** (FOCUS, slice-2): an engine "dim the rest" mode (dimming follows only selection marks);
  `dimRest` was dropped from the focus behavior until then (v5's focus never dimmed).
- **Snapshots' gaps against v5** (SNAPSHOTS, slice-2; V5-GAPS, slice-6): the state server's list, fetch and remove (the
  viewer has no state server: the author).
- **Sequence's gaps** (SEQ-BAND, slice-2; V5-GAPS, slice-6): one Sequence node for an ensemble group (EC-349: Scene has
  no group row for an ensemble yet).
- **The band's ligands: atoms and contacts** (SEQ-LIGANDS, slice-9): a ligand is one chip; Seq\*'s per-atom form
  (`block.form: atoms`, a position a heavy atom) needs the molecule described with its atoms and the link table joined
  per atom, not per residue. Seq\*'s contact arcs (a ligand to the residues within 4 Å) are not drawn: Seq\* draws a
  `pairs` node given to it, but the band has no contacts to give: the plugin would compute them (the engine's lookup per
  ligand atom, made once a structure and kept per its data), describe a `pairs` node a ligand over the complex's units
  and draw it as a track of its own (`contacts`, off by default, in the tracks list, not a kind: arcs across a row of
  many chains read as clutter by default). Measure the description's cost on a large structure first.
- **The band's shell workarounds** (SEQUENCE, slice-5): the seamless join is viewer CSS; `@molstar/ui`'s shell should
  offer a seamless band view, replacing it (the hover label is the shell's band relay now).
- **The shared parts Struct\* does not compose yet** (the shell's reconciliation): `view.expand` and `view.fullscreen`
  stay the viewer's while the shell's take no `on`; a pane's toolbar button stays the viewer's (a toggle that reveals
  the view, past the panes' open list and kept place); a band's kept size is mirrored to the `layout` store while a band
  leaves the layout hidden.
- **The Copies control** (SEQUENCE, slice-5; FIX-1, slice-6): an assembly's copies of a chain show as one row (`A ×60`)
  whose hover and selection reach every copy; a choice of one copy in the Sequence inspector is not built.
- **A lazy part's settings** (EXT-DATA, slice-6): the host doesn't apply a lazy extension part's `settings` (PDBe's and
  RCSB's autoAttach, showTooltip, server URL; their defaults equal v5's).
- **Stub-declared representations** (EXT-DATA, slice-6): a stub can't declare a representation, so RCSB's clashes are in
  the catalog only after RCSB loads (reachable meanwhile through its preset and `rcsb.show-clashes`); DNATCO's confal
  pyramids and NtC tube likewise (its presets and `dnatco.show`).
- **Kinemage's rail tab** (EXT-ANALYSIS, slice-6): the `.kin` format is composed; the conditional tab "Kinemage" (views,
  frames, masters, groups with eyes, Next frame) is not, so those are not reachable in the Struct\* viewer yet.
- **The Tunnels row** (EXT-ANALYSIS, slice-6): SB NCBR's tunnels are the scene's root shapes (v5's); the design's Scene
  other row "Tunnels" (a list with label, type, color, eye, focus) is not built.
- **Model export's PDB** (EXT-ANALYSIS, slice-6): v5's model export is the built-in `export.models` (mmCIF, BinaryCIF, a
  ZIP for several; the Export card's Models section); the design's PDB format (the model-export extension's `to_pdb`) is
  not offered: a format of the built-in's or an extension's section, the author's call.
- **PDB in model export** (the author, 2026-12-01: "we don't need now; maybe later"): the design lists it; v5's export
  offers mmCIF and BinaryCIF only.
- **Edge cases not built, with no owner** (MEASURE, slice-6): EC-3, 34, 41, 76, 122, 144, 161, 170, 186, 187, 208, 227,
  247, 254, 255, 269, 311, 316, 317, 322, 325, 351, 353, 360, 367, 379, 381; and the doubtful ones: EC-332/333 swapped
  in `log.test.ts`, EC-327's numbering order, EC-165 and EC-340 dropped against their rows. EC-247's events are emitted
  (`canvas`: `resized`, `context-lost`, `context-restored`); a node that cannot draw is not reported. EC-316 is built
  (`config.themes.palette.legacy` at an open without a palette). Slice-8's review sorts them: built, owned or dropped.
- **Config dropped until read** (PLUGIN-FIXES, slice-8: declared, read by nothing; a key comes back with what reads it):
  `reporting.toast.minSeverity` and `holdMs` (the viewer's toasts); `interaction.touch.holdMs` and `hover` (EC-325: a
  tap the click, a hold the label); `interaction.plot.click` (a plot's cell selects or marks);
  `interaction.labels.maxLines` (a label's cut, "+ N more"); `interaction.channels.<name>.color` (a channel's 2D color
  over the theme's); `interaction.granularity.lasso` (a lasso, not built); `canvas.contextRestoreTimeoutMs` (an image
  waits for a lost context); `canvas.frameBudgetMs` (the default look's frame bound, a heavy-lane test);
  `particles.star.tomograms` (a STAR file's tomograms, `first` or `all`); `component.reresolveOnFrame` (EC-269:
  components re-resolved per trajectory frame). The per-representation palette (EC-317: a representation whose theme has
  its own palette keeps it, marked, when the scene's changes) has no key and is not built.
- **`@molstar/ui`'s `typecheck:storybook`** (REMOVE, slice-7): 16 type errors in its stories and tests, from before
  slice-7; never in CI. Fixed, then added to CI's lint job beside `styles:check` and `icons:check`.
- **`helix` and `sheet` on synchronous paths** (V5-3, slice-8): commands attach the secondary structure first
  (`targets.prepare`); the synchronous reads (a command's `check`, hover, layers, measurements, code's `resolveLoci`)
  select nothing on a structure nothing attached it to. Attach on those paths' first read (an async refresh).
- **Formats in the session's language** (CI, 2026-12-02): Volume lists its readers' and transforms' definitions eagerly
  (`session.transformers`, +26 kB gzip on the default composition) so a session with a map opens again; a lazy language
  (a feature naming its kinds, its chunk loaded before the tree is read, as a stub's `session.kinds`) would keep them in
  the chunk. Structure formats other than mmCIF (PDB, GRO, …) are probably not in the language either (not checked: the
  built-in list has only mmCIF's; v5's test expects `trajectory-from-pdb` dropped): a test, then the same fix.
- **Viewer followups (menus, selection, keys)**: the scene search's Escape with the field empty closes it and ends the
  tool in one press (its close does not prevent the key, `views/scene/scene-view.tsx`), and the focus falls to the page:
  one press one layer, the focus back to the search button. The Snapshots view's tests build one scenario across a
  describe (`{ shuffle: false }`): each its own fixture. A removed snapshot's notice expires before a keyboard reaches
  its Restore (a hold while the panel has the focus, or a longer time). The canvas menu's title words ("ASP 194 label
  173 Chain A …"), the command search's matches on scattered letters ("color" finding "Build a chemical component's …"),
  a scene node's Focus (Polymer zooming deep, Cartoon with none): for the authors. `scene-view-actions` › the
  inspector's representative saw 3 renders for 1 once in a full quick run: watched.
- **The novice pass's viewer notes (2026-12-06)**: a parent row's eye stays open with its only child hidden (until the
  scene tree takes `cascadeShown`); the eyes' and rail buttons' state not read (`aria-pressed`); Opacity 0 hides a
  representation with nothing on its row; the selection bar's Color gives no feedback by keyboard, Hide's notice says
  "transparency 100 %"; a hidden residue stays hidden after the selection is cleared, its notice over the previous one;
  Export's Image starts with axes, scale and legend off while the canvas shows them; the phone sheet shows ~4 rows of
  the tree and ~3 of the inspector; Paste data's box in a proportional font. For the authors.
- **`@molstar/ui`'s new components to adopt** (the authors' call): a legend that acts (an eye, a select and a menu per
  entry, a header: the canvas legend in `views/looks/stage-looks.tsx`); a cascading eye (`cascadeShown`, for a parent
  row whose children are hidden); a changed view's mark (`markChanged`, a dot on a view's rail button while something
  changed out of sight).
- **A first-time user's notes on the viewer** (for its authors): the status toast's Undo goes in about 5 s, before a
  slow reader reaches it (History's Undo stays); a scene search's results show no parent (two "Ball & Stick" rows); the
  state tree shows "String", "CIF File"; Lighting's Shadow beside Illumination's Shadow enable, and Molecular Surface's
  two Opacity rows, read as duplicates; the command palette has no command to add a state snapshot; a second copy of a
  loaded structure is stacked over the first without a word; the inspector at 1024 × 768 shows about 250 px of a
  Molecular Surface's form.
- **Auto-crop past what a format holds fails only as it is encoded**: the cropped size is known once the frame is
  rendered, so an image over WebP's 16,383 px a side is refused after its render, not by the plan
  (`features/export/plan.ts`, `pastFormat`).
- **The minimal plugin is big**: 1,013 kB gzipped, 794 of it the engine (2026-12-24;
  `packages/struct/_measure/sizes.mjs --without`). Antialiasing's tables (SMAA's) are 46. What else is left is named by
  the renderer or the representations (`@molstar/graphics`): surfaces made on the GPU, merged and paged drawing,
  volumes, labels. As parts or lazy loaders, as the canvas's are (plugin › Canvas › Parts), or all of the graphics after
  the start (about 600).
- **Element Symbol's legend says carbon grey while carbon is drawn by chain**: the theme's own legend
  (`@molstar/graphics` `theme/color/element-symbol.ts`, `legend: TableLegend(colorMap)`) lists every element in its
  color map, carbon's 0x909090 (0x999999 lightened), whatever `carbonColor` is (`chain-id` by default, so carbons draw
  by chain); `features/look/drawn.ts` cuts that table to what is drawn and passes carbon's entry as the theme gave it,
  so the canvas corner and the theme help say grey (found on 1CBS: `carbonColor` `chain-id`, the corner's C `999999`).
  The viewer's swatch already paints carbon's band with its carbon theme's (`views/looks/swatch.ts`, `carbonOf`). The
  theme's legend is wrong, not the viewer's. Either the theme's legend follows `carbonColor` (a graphics change, v5's
  legend alike) or Struct\*'s cut does (`drawnLegend` reading `carbonColor`, as the swatch does); how carbon then reads
  in a legend (its entry dropped, "C: by chain", the chains' entries in its place) is the authors' call.
- **The screen-effects extension in Struct\***: its effects and shader backgrounds are not in Struct\*'s Canvas settings
  (a generic effects section composed from the extension, and two app dependencies); origin/master's changelog says
  Struct\* shows shader backgrounds, not true on this line. For Struct\*'s authors (`@molstar/ui`'s slice-6, Gate 0).
- **Reset layout takes the sequence strip away** though a structure is loaded (it is put there as one loads). Done when
  a reset leaves the layout a load gives.
- **`camera.frame` with no canvas aims at the old place** of a structure moved by a decorator (`frameSpheres` skips a
  structure made of another; a volume's is right). Done when the last of a chain is framed, by a test.
- **A document of an app: its work follows the document's size**, not the change's: one color of 5,000 parts takes 0.37
  s, of which the collection 137 ms, the tree 51, the cells 49, the identity 44. And what waits for a canvas is written
  beside the lane, once it is idle: a run that starts in that moment is not kept out (a lane run of the plugin's own,
  with no step, would).
- A particle pack by address reads past the policy (`packages/engine/core/src/state/helpers/particle-pack-source.ts`:
  its own `fetch` for the first bytes, each range and the length): `AssetManager.openRange` in its place, which first
  needs the pack's own length where a server exposes no `Content-Range` (a presigned address), else such a pack is read
  whole.
- **Commands that load their code inside their own run** (`lazyChunk`: data loads, volume, particles, MolViewSpec) do
  not look at the signal while it loads, as `lazyRuns`' do. Done when a cancel in that time changes nothing, by a test.
- **Own actions that are no commands**: Measure's bar, Illumination, the pane toggles: no key, not in the command menu.
- **The axes raised, and the scale line off, by wrapping the canvas's props** (`features/canvas/helper-raise.ts`) until
  the canvas takes such an inset itself (`@molstar/graphics`').
- **A built-in keyword asked again on a million atoms takes 16 ms**, its bound 0.5 (`selection/_test/scale.test.ts`, the
  heavy lane): a lookup, or the bound says what it costs.
- **Extended PDB ids in particles**: a target set by its PDB id reads four characters only (`pdbOfUrl` in
  `plugin/src/features/particles/model.ts`, `isPdbId` in the viewer's `particle-inspector.ts`,
  `particleTargetSourceFromPdbIdOrUrl` in the engine): use core's `util/pdb-id.ts`. A MolQL `atom.model-entry-id` test
  compares the file's id as written.
