# Fixes: slice-2's small findings

Slice-1's three carried items (`../slice-1/fixes.md`, Open) fixed here, below.

## Open

Placed at the close (the re-plan, 2026-11-27: extensions first, then fixing): slice-3 takes what blocks it; the rest is
slice-4's Open, carried, frozen but for bugs that block slice-3.

### Slice-3

- **Scene keeps an empty Focus group** (the orchestrator's look at TOOLBAR, 2026-11-27): after Esc or Clear focus, Scene shows "Focus · nothing focused". The group goes with the focus. Owner: SCENE-OTHER (Scene's rows).

### Slice-4, carried

- ✓ (HOVER-PERF, HOVER-PERF-2, slice-4) **The hover allocates ~4.25 kB a step more** (PAE-BOX's bench, 2026-11-29; the author: "slice-4 for the hover perf"): struct-plugin's `hover.quick` fails "through the engine" and "with the engine highlight" by about +4.25 kB a step, the same at the merge base `5fff0fd66` and already at slice-2 (`d0b8b5481`, `packages/struct/TODO.md`). Bisect, trim to the baseline. Owner: HOVER.

- ✓ (UI-FIX, slice-4) **A Select's unavailable options** (the orchestrator's look at VIDEO, 2026-11-29): video export's animations that cannot play are selectable, their reason in the label; the shared Select needs disabled options with a reason. Owner: a `@molstar/ui` pattern lane.

- ✓ (UI-FIX, slice-4) **The busy card covers the panel** (the orchestrator's look at VIDEO, 2026-11-29): the shell's busy overlay is centred on the window and covers Export's form while it renders; centre it on the canvas. Owner: the shell's owner.

- ✓ (DATA-FIX, 9f6234d89) **The confidence track's band edges** (MODEL-ARCHIVE-2, 2026-11-29): the track's binned palette puts a score of exactly 90, 70 or 50 one band higher than the 3D theme's "above 90" rule. One rule for both. Owner: MODEL-ARCHIVE's agent.

- **A click on a Scene row once closed the panel** (the orchestrator's look at MODEL-ARCHIVE, twice, 2026-11-29: right after a load, on "Other" and on "Sequence"); a click by its ref did not. Watched; reproduce first. Owner: SCENE.

- ✓ (DATA-FIX, 9f6234d89) **A level drag's end says "'Isosurface' is so already"** (the orchestrator's look at VOLUME-2, 2026-11-27): the status line reports the release's own run as a no-op after the drag moved the level. The gesture's last run should be silent, or the drag's one result said. Owner: the fix stage, or VOLUME-2's agent beside a later lane.

- ✓ (CLIPPING-3, slice-4) **Clipping's Through chips don't scale and have no All or None** (the author, 2026-11-27, with a screenshot of New cuts: "this might not work very well if there are many representations; and also missing select none/all options"); they show raw type ids ("ball-and-stick"). Owner: CLIPPING-3 (CLIPPING-2's agent): one shared representations field, a summary ("Cartoon, Ball & Stick", "All representations", "2 of 7") opening a checklist with All and None, the registry's labels and a search past a few, the chain picker's pattern; used by New cuts' Through, a cut's Cuts through, and Selection's Representations wherever a list of representations is picked.

- ✓ (TRIM, slice-4) **The plugin's minimal bundle has no headroom** (the orchestrator, 2026-11-27, at SELECT-3's merge): +145.1 kB on LEGENDS' and SELECT-3's eager wiring, the bound raised to +147 kB. The next trim: the reporting catalog (`reporting/codes.ts`, 1,397 lines, all eager: its messages could load with the first report), and `behaviors/registry.ts` (806 lines). Owner: a TRIM lane after the fix stage, or the next lane in reporting.

- `state.run-action`/`state.apply` with bad params before the lazy part has loaded are refused as `failed` (`struct.state.bad-params`), not `invalid` (STATE-TREE's fix round, 2026-11-27): `check` reads the part's definitions. Owner: the next lane in the state tree.

- An export test failed once in a shuffled run (PARTICLES' fix round, 2026-11-27; the in-file shuffle, where Snapshots' chained tests fail by design): check it file-shuffled. Owner: the next ORDER-FIX.

- ✓ (DATA-FIX, 9f6234d89) **Format sniffers log errors on a truncated BinaryCIF header** (the orchestrator's look, 2026-11-27): `looksLikeMmcifParticles` and `sniffCifVariant` decode the first bytes' msgpack and throw "truncated: no value at byte 65740", logged as errors on every load of a large bcif. A sniff should read a short header without throwing. Owner: a later data lane.

- `packages/struct/plugin/src/behaviors/registry.ts` is 806 lines (`file-size`, at EXPORT-2's merge): split or say why it stays whole. Owner: the next lane in behaviors.

- ✓ (HOVER-PERF: not reproduced, the fixture's clock fixed, slice-4) **`canvas-marks.test.ts` › a hovered bond lights and labels its atoms … failed once in an unshuffled full run** (on SEQ-BAND-3's merged tree, 2026-11-27): passes alone and in two full reruns; a cross-file leak or a timing dependency in the hover feature's tests. Owner: the fix stage (slice-4), unless it recurs.

- ✓ (HIST-LOG-2, slice-4) **The Log apart from History** (the author: "the log we should show together with history i think"; "we should simplify the log categories. maybe few icons for the most important stuff, rest a popover with extra options"; Prism's History: Steps above, the Log below in one panel). HIST-LOG made the Log a card of its own with nine filter icons. Owner: HIST-LOG-2.

- ✓ (UI-FIX, slice-4) **A gap between Snapshots' list and its editor** (the orchestrator's look, 2026-11-27, `Viewer/Snapshots/Editor`): about 80 px empty under eight rows before the editor; the list should take its rows' height (or the editor sit at the foot on purpose, said in the spec). Owner: FIX stage B.

- ✓ (UI-FIX: not reproduced at 048e23462, slice-4) **An empty band under the closed Superpose header** (the orchestrator's look, 2026-11-27, `Viewer/Selection/Superpose`): the foot's slot kept while closed (its strip half fixed by FORMS-2). Owner: slice-4's fix stage.

- ✓ (UI-FIX, slice-4) **Help's clicks table overlaps** (the orchestrator's look, 2026-11-27, `Viewer/Help/Conflict`): "Double click on nothing" runs into the Interact column (its cell neither wraps nor cuts); "⌘ Click on nothing" wraps the key apart from its words; the cells' words are long ("Focus; The tool's pick, while one is on"). The layout check missed a cell overlapping its neighbour: an L-rule for table cells. Owner: FIX stage B.

- ✓ (HIST-LOG-2, slice-4) **History's and the legends' words** (the orchestrator's look, 2026-11-27, `Viewer/History/After work`): a color step reads "Color by all" (the target where the theme should be: "Color all by secondary structure"); the Secondary Structure legend shows raw names ("alphaHelix", "threeTenHelix"), through `nameToLabel` or the theme's own labels. Owner: FIX stage B (or the next looks lane).

- ✓ (DATA-FIX, 9f6234d89) A refused read past the policy's `maxBytes` says "The load failed: nothing was read", losing the bound's reason (HOME-2's finding, 2026-11-27). Owner: a later data lane.

- Seq*'s `pairs-filter-bins` fails in one shuffled order (HOME-2's run, 2026-11-27; seeded reruns pass): an order dependence in Seq*'s tests. Owner: Seq*'s next lane.

## Fixed

Moved from Open at the close, by the lane that fixed each:

SELECTION-ANY, item 0 (`ac667e6b0`):

- ✓ **The atom menu's Color… refused** (the author, 2026-11-27, with a screenshot: "trying to color a residue with right click errors with 'a layer holds a query, never atoms'"): `scene.pick`'s target is a bundle; `selection.layerTarget` writes a bundle as its query only for the live selection; `representation.hide` refuses the same way. Owner: SELECTION-ANY, item 0 (its first commit, merged ahead).

SEQ-LEAK (`0724eedd2`):

- ✓ **Seq\* viewer errors across test files** (LOOKS-3's runs, 2026-11-27): `style.getPropertyValue is not a function` (`packages/seq/viewer/src/canvas/css-tokens.ts`) uncaught in `stage.test.tsx` when the run includes `packages/seq`: a Seq\* viewer left mounted by an earlier file meets the stage test's stubbed `getComputedStyle`; every test passes, the run exits 1. Owner: the next ORDER-FIX.

TOOLBAR (`8bc9f017d`; Escape, the dim), LEGENDS (`1c35e33da`; the legend), LOOKS-3 (`7f632c11a`; the swatch), SELECT-3 (`eb0239b2c`; the mark, the words), FORMS-2 (`642c5bd67`; the strip):

- ✓ **The orchestrator's walk of the core tasks in `apps/struct-viewer`** (2026-11-27: load 1TQN, recolor, select, color the selection), what it found beyond the author's look:
  - Escape leaves the focus (its Scene group and visuals stay). Owner: TOOLBAR.
  - The inspector's legend for Element Symbol lists the whole periodic table (H, D, T, HE, LI …); the canvas legend lists the elements present. Owner: LEGENDS.
  - The Element Symbol swatch is painted as a rainbow: a swatch shows what it applies. Owner: LOOKS-3.
  - A selected residue's mark is green on a green cartoon; a color applied to a selection can't be seen until the selection is cleared. Owner: SELECT-3.
  - "Colored 1 structure" after coloring one residue: the status names what was colored. Owner: SELECT-3.
  - Selection's Color | Transparency | Glow | Material strip wraps (Material on a line of its own) and the swatch row wraps; the layout check did not catch the strip. Owner: FORMS-2 (and the strip rule).
  - The panels dim for a second or more while a load runs. Owner: TOOLBAR (the busy overlay's rule from EXPORT-2: a person's blocking task past its delay only).

LOOKS-3 (`7f632c11a`; `28244912c`, `b3925560d`):

- ✓ **Particles' inspector words** (the orchestrator's look at PARTICLES, 2026-11-27): a failed target's line says "failed" without its reason; a list's facts list every kind with "none" (Entities, Compartments, Fibers); the list's row label repeats "(frame 0)" beside its frame row. Owner: the fix stage (FORMS-2 or LOOKS-3).

- ✓ **Export's crop: Auto-crop has no margin, and no button says which crop is on** (the orchestrator's look at EXPORT-2, 2026-11-27): the auto box touches the ribbon's edge; Auto-crop and Crop look alike whether on or off; the preview appears seconds after the section opens. Owner: LOOKS-3 or a later Export lane.

- ✓ **Preset previews don't show what applies; the tooltip covers them** (the author, 2026-11-27, with screenshots: "the previews don't really show what will be applied"; "and tooltip is often in a way"). On 1CBS, resting on Polymer cartoon or Automatic draws thin traces: LOOKS-2's coarse preview at `quality: 'lowest'` (a cartoon at lowest quality is a trace), likely taken because the first build (shader compile) passes the 200 ms budget on a small structure. A cut description's tooltip opens over the canvas's middle, on the preview. Kind: a bug and look. Owner: LOOKS-3: a preview at the quality the preset applies (the budget measured after the first build, or warmed; coarse only past a size gate, and coarse that keeps the type's look, never a trace for a cartoon, with its "· coarse preview" note); a row's full description in the menu's own detail line or a tooltip placed beside the menu, never over the canvas while a preview shows. Proof: a test that a small structure's preview runs at the applied quality; the layout check.

SELECT-3 (`eb0239b2c`):

- ✓ **Select mode replaces instead of adding** (the author, 2026-11-27: "selection mode should be additive by default imo and toggle on click. this needs iteration too"). v5's Select mode toggles a click's part in and out of the selection; ours replaces it: a fidelity miss. Owner: SELECT-3: in Select mode a click toggles (adds, or removes when already selected), Shift extends a range, a click on nothing clears (as now); the toolbar's selection chip and the summary follow; tests against v5's selection mode.

- ✓ **The color picker loses its swatches** (the author, with screenshots): after a pick, the picker's palette rows render empty (a blank band between the lightness bar and the value). Kind: a bug in ui's color picker. Owner: SELECT-3.

EXPORT-2 (`616ca33a7`; Camera `1f75ee5b0`):

- ✓ **The export preview renders while Export is closed** (the author: "the 'screenshot' stuff constant runs on the background (see the 320x267) when changing things"). Owner: EXPORT-2 (item 3: the preview lives only while Export › Image is shown).

- ✓ **Camera's Load/Save viewport** (the author: "we don't need load/save viewport for the camera"). Owner: EXPORT-2.

- ✓ **Export › Image's crop and its noise** (the author, 2026-11-27, with screenshots): "the image export crop should be resizable"; "the auto-crop should be the default"; "it could end up in weird 'selected' state"; "later depending on if animation export is loaded, it should be part of the same panel"; "when switching transparent on and off (and the other props too), the task panel shows up. and then the small resolution pops in the bottom left. that's very bad UX!"; "it seems to be triggering the 'big overlay' almost immediately in general." Kind: look and a bug (a preview reported as a person's task; the busy overlay without a threshold). Owner: EXPORT-2.

CLIPPING-2 (`db75b4936`):

- ✓ **Clipping's UX** (the author: "the clipping UI/UX is really bad. also the clipping gizmos remain visible even after the clipping panel is closed etc ... like -- really?"; the screenshot: a cut's handles and its ghost ellipse over the canvas with the Selection panel's other sections open). Kind: the tool outliving its section, and the section's design. Owner: CLIPPING-2, after a look at Prism's and v5's clipping with the author's core tasks, not a story.

TOOLBAR (`8bc9f017d`):

- ✓ **Esc, the toolbar's Expand and its "…"** (the author, 2026-11-27: "also make esc clear the selection too"; "include the expand viewport icon in the main toolbar"; "better icon than ... on the canvas toolbar?"). Owner: TOOLBAR (with CLEAR-FOCUS): after tools and overlays in Esc's order, Esc clears the focus and the selection; Expand (the viewport) a button on the toolbar, not only under More; More's icon one that says what it holds (view options: spin, measure, canvas settings, export), chosen against the icon set with its tooltip.

- ✓ **No way to clear the focus from the canvas** (the author, 2026-11-27, with Prism's toolbar button: "should we add 'clear focus' to the toolbar. currently it's very hard to figure how how to remove the focus visuals when you click on something"). Kind: missing feature (Prism has it). Owner: CLEAR-FOCUS: a toolbar button shown only while something is focused (Prism's icon, "Clear focus" with its key in the tooltip), `focus.clear`; Esc clears the focus when no tool or overlay is open (after them in Esc's order); a click on empty canvas unchanged (INTERACT's: Interact resets the camera, Select clears the selection).

ORDER-FIX-3 (`1e9f7d3c1`):

- ✓ **`story-card.test.tsx` fails in an unshuffled full run** (on SEQ-BAND's merged tree, the Markdown host's link table): another file leaks into SNAPSHOTS' tests, beside their shuffled failures. Owner: ORDER-FIX-3, first in the queue.

LEGENDS (`1c35e33da`):

- ✓ **Legends in the inspector are bad** (the author, 2026-11-27, with screenshots: "the legends are really bad. i suggest we keep them in the params menu for now mostly, and maybe add 'show legend' option to the ... menu in the scene tree?"). Today a representation's quick section shows the theme's description, its legend and "Hide on canvas" under the color swatches; the canvas shows a "Chain Id" legend card with no entries. Kind: look and a bug (an empty legend drawn). Owner: LEGENDS: the legend only under Color theme in the full params form; "Show legend" (checked) in the representation row's "…" menu in Scene, toggling that representation's legend on the canvas; an empty legend never drawn.

FORMS-2 (`642c5bd67`):

- ✓ **Segmented controls used too widely** (the author, 2026-11-27, Export › Models: "this is quite bad UI too imo. I think going with dropdowns for these is better. The 'segmented' (or whatever we call it) select should prolly be used in a more targettted way"). Kind: missing design (a rule for when a segmented control fits: few short options switched often, a mode the person flips; else a select, a boolean a switch) applied across every view. Owner: FORMS-2 (Models itself in EXPORT-2).

- ✓ **Settings' behavior rows on hover** (the author: "the settings options get weird hover"): the Options button's icon renders its name, "sliders-horizontal", as text over the description (the icon not registered); the description is cut mid-word. Owner: FORMS-2.

- ✓ **Selection's Color · Transparency · Glow · Material strip wraps Material alone** (the orchestrator's look, 2026-11-27, `Viewer/Selection/Superpose`): `strip-wrap` now catches any wrapped strip of names. Owner: FORMS-2.

INTERACT (`25f193245`), CLIPPING (`41c44122e`; the measure), SCENE-2, SETTINGS, LOOKS-2 (as marked):

- ✓ **The author's batch, 2026-11-26** (14 screenshots of the app on 1TQN), by lane:
  - INTERACT (HOVER's agent; the canvas, picking, the toolbar, Show as):
    - a click on empty canvas posts "'selection' selects nothing" (bug);
    - Chain granularity still highlights a residue (bug);
    - the select granularity misses "All instances" (Prism's; v5's);
    - the toolbar: Interact/Select mode switchable there; minimal: the mode, Reset camera, then More (spin, canvas
      settings, measure?) ("the spin button dont really like that");
    - Show as Spacefill draws dots (bug);
    - "No structure or component '<ref>'" after a scene action (bug, a stale ref).
  - CLIPPING (SELECTION's agent, with the tool chip): measure between centroids as v5 ("distance always worked between
    centroids"), no "needs 2 atoms" error; angle and dihedral on the canvas.
  - ✓ SCENE-2 (`43b8f3790`): the Focus group "prolly too overcomplicated"; focus from the Entities subtree ("currently
    doesn't work"); Entities' lowest level a ligand's residues, label and auth ids where they differ.
  - ✓ SETTINGS (`73c189a26`): the canvas settings searchable, no heading over a one-item section.
  - ✓ LOOKS-2 (`8f164ff48`): Element symbol coloring with carbon colors (v5's); the preset preview for
    large structures and with the menu over the canvas, telling thumbnails; Styles' and Preset's quick rows first;
    the light/dark theme switching the canvas background.

INTERACT (`25f193245`):

- ✓ **No hover on volumes, shapes or other loci** (the author, 2026-11-26: "no hover label on volumes. do we have
  default label provider for all types of loci?"). No: `pickAtoms` drops every non-atom pick, so the engine's label
  providers never see one (HOVER's followup, now owned). Owner: INTERACT (item 7).

- ✓ **A right drag pans and opens the canvas menu** (the author, 2026-11-26). Kind: bug. Owner: INTERACT (item 8): the
  menu only on a right click within the click slop.

- ✓ **The command menu won't close without its focus** (the author, 2026-11-26: Esc doesn't work once focus left it;
  only refocusing or the opening button closes it). Kind: bug (a shared overlay rule). Owner: INTERACT (item 9): Esc
  and a press outside close the topmost overlay; one Escape order for the viewer.

HOME-2 (`b539eeabe`):

- ✓ **A fold kept open animates when its view comes back** (the author, 2026-11-26, Home's Download file). Kind: look
  (a shared pattern). Owner: HOME-2 (item 5): ui's `Expandable` animates on a toggle only.

SELECTION-ANY-2 (`b3a3b810b`):

- ✓ **The structure-only actions on a selection of other kinds** (the orchestrator's look at SELECTION-ANY, 2026-11-27): with one volume cell selected in the app, the chip's Color, Show as and Hide are enabled and Color's Apply does nothing, silently; Selection's head greys Expand to and Around. The viewer's jsdom tests pass. Owner: SELECTION-ANY-2.

PROGRESS (`4d97a1ed9`):

- ✓ **A download's pill shows no progress** (the author, 2026-11-27, with a screenshot: "structure download doesn't show progress now"): the status line's pill for "Download structure" spins with no bar or bytes. The pill draws a bar only from its root task's own progress (`ui/src/status/status-line.tsx` ~345, the bridge `viewer/src/status.ts` ~131); a download's bytes are likely reported by a part under it. "Now": check whether TOOLBAR's bridge change (holding tasks, the pill until the overlay) dropped it. Owner: PROGRESS.

VOLUME-2 (`423179b1b`):

- ✓ **The volume level controls** (the author, 2026-11-27, with screenshots: "the volume control doesn't show what's the current iso value! also the histogram is missing (but shows for normal volumes) however, 'scrubbing' is broken for the normal density on the control"): Density streaming's 2Fo-Fc and Fo-Fc rows show markers but no value (no number, no field to type one) and an empty well (no histogram); a downloaded map's Levels histogram shows, but dragging its marker does not move the level. Owner: VOLUME-2.

SEQ-BAND-2 (`e08a04055`):

- ✓ **The floating stage pane covers the sequence band and the overlays** (the orchestrator's look at PLACES, 2026-11-27): it opens at the stage's top-left over the band, and the band's divider line is drawn over the pane (the stacking order). Keep it inside the canvas below the band by default, above every stage chrome. Owner: SEQ-BAND-2 or the fix stage's layout lane.
- ✓ **The sequence band isn't the agreed one** (the author, 2026-11-27, ours beside Prism's: "the seq view isn't how we agreed to do it either (on the same 'ink' as the canvas) and this was already implemented in prism (although i do want to keep a separate section now, not the overlap we had there)"). Ours: a framed card on its own background, the whole chain squeezed into one overview strip, its track named "letters", no ruler, no secondary structure. Prism's: on the canvas's ink, a ruler with residue numbers, residue boxes, the secondary-structure track, a range brush. Kind: design not followed (views.md: "on the canvas's background"), a port missed. Owner: SEQ-BAND-2: Prism's band ported (its tracks, ruler, brush, on the canvas's ink) into the separate section above the canvas; checked in the app, not only a story.

ORDER-FIX-2:

- ✓ **An intermittent cross-file test leak**: `hover/_test/stale.test.ts` › the engine's labels failed once in an unshuffled full run (passes alone and on a rerun). Owner: the order-fix agent (a9ab199dcc295c7ad). Cause: the label registry's wall-clock budget under load; the tests on a manual clock. With it, the shuffled leaks in `tasks`, `stage`, `history-view`, `help-view` (their setup).

SUPERPOSE-2 (`9b6da34b2`):

- ✓ **Superpose's look** (the orchestrator's look, 2026-11-27, `Viewer/Selection/Superpose`): the five methods wrap into a column of full-width segments under a "Method" label repeating the choice (a select, or a strip that fits); the reference select has no label; a "Superpose" button shows under the closed section; the options (Pair residues by, Atoms) open above the structures (v5 folds them). The layout check caught none: a wrapped segmented control and an unlabelled field are worth L-rules. Owner: SUPERPOSE-2 (a fix round at the next free slot).

SUPERPOSE (`d584d5fad`):

- ✓ **Superpose reads one selection** (the author, 2026-11-26: "the superposition will require multiple selections
  too"). v5 picks per entry: a chain per structure, atom picks paired in order across structures. Kind: missing feature
  (v5's fidelity). Owner: SUPERPOSE. Done when: per method, each structure's contribution pickable in the section, the
  atom pairs shown with the reason while unequal, every v5 option reachable; tests.

SINGLE (`struct/single`):

- ✓ **A single-file viewer** (the author, 2026-11-26: "will we be able to create a static bundle too? so some people
  could open just a single js file"). The build has it (`config.single`, Prism's `app.md` §2); Struct*'s app doesn't
  set it. Kind: missing feature. Owner: SINGLE (after the quality pass). Done when: `struct-viewer.js`, every lazy part
  inlined, built with the app, checked in Chrome by a smoke page opening it from a file with no other script request.

LOOKS-2 (`8f164ff48`):

- ✓ Settings' search finds nothing for look settings ("fog" lives in the canvas card): Settings' search should list matching canvas-card rows with a way there (SETTINGS' question, 2026-11-27; LOOKS-2).

- ✓ Settings' Behaviors rows cut their labels to half the row (the switch mid-row, three lines a behavior); a search keeps empty category headings; device labels in Title Case or raw ("Pixel Scale", "Xr") (the orchestrator's look, 2026-11-27). Owner: LOOKS-2 item 0.

SCENE-2 (`43b8f3790`):

- ✓ **No border between Scene's tree and its inspector** (the author, same day). Owner: SCENE-2 (item 4).

- ✓ **Branched entities in the tree, with SNFG symbols** (the author, 2026-11-26: "do we have a good support for
  'branched' (sugars generally) in the entity tree? Maybe we could even show SFNG icons"). No: the tree has no branched
  handling. Owner: SCENE-2 (item 4): a ui glyph for an SNFG symbol, the saccharides as leaves.

- ✓ The focus surroundings' default `nciParams.type.name: 'interactions'` fails its own params check (allowed: cartoon, ball-and-stick, spacefill); Settings sends only changed params to get around it. Fix the default in the plugin (SETTINGS' finding, 2026-11-27; LOOKS-2 or SCENE-2).

HOME-2 (`b539eeabe`):

- ✓ **Home's wells against Prism and v5** (the author, 2026-11-26): descriptions right-aligned?; the Data help without
  padding ("again!"); "what the hell is that download panel?" (ours pastes data; v5's and Prism's Download is the
  `Download` transformer: Url, Label, As Response, Decompress); "periodic box ui together with file imports doesn't
  make sense. how did that get in?" (slice-1's DATA put the box on the trajectory load, `aae1b3c5c`; HOME kept it,
  `6217cb808`; no one checked it per source against v5). Kind: fidelity and look. Owner: HOME-2 (QA-FIDELITY's agent).

MOVE (`5596f483b`, MOVE-2 after):

- ✓ **Move is two commands** (the author, 2026-11-26: "the move section also needs the same treatment"). Kind: missing
  feature (Prism's move; v5's transform). Owner: MOVE (after CLIPPING, reusing its gizmo binding). Done when: Prism's
  handles and section, v5's transform params, Reset, Move… in Scene's rows; tests; looked at in the pane.

SELECTION-2 (`c970cfeac`):

- **Measure: a click adds, a measurement is editable** (the author, 2026-11-26, beside Prism's section: "when i add
  measurement, i should be able to edit it (its properties), not just remove it"; "Maybe we could click the type of
  measurement and it directly adds it? prism had that already, we should iterate on that"). Kind: design and fidelity.
  Owner: SELECTION-2 (`briefs/selection-2.md`, items 2 and 3).

SELECTION-2 (`c970cfeac`):

- **The Selection summary's "…" carries too much** (the author, 2026-11-26: "the ... here carries quite a lot of
  weight...."; it holds Previous selection, History, Named selections, Save as, Select all, Invert, Subtract from every
  component, Expand to, Around). Kind: design. Owner: SELECTION-2 (SELECTION's agent, after CLIPPING). Done when: the
  common actions visible on the summary (a short row or chips), the rest grouped where they belong (History and Named
  as a fold or the summary's own menu), the design amended; tests; looked at in the pane.

EXPORT (`fb86c2747`):

- **Two cross-file flakes** (FOCUS's runs, 2026-11-26): looks "Color by's help" fails in full runs and passes alone;
  seq/viewer theme "unchanged theme keeps the version" failed in two shuffled full runs. Kind: test order (files share
  their registry, `isolate: false`). Owner: EXPORT (LOOKS' agent, first item) for the looks one; the seq one with it,
  as the same kind. Done when: each file restores what it changes; ten full shuffled runs without either.

EXPORT (`fb86c2747`):

- **The image export is a wider stand-in card, apart from an Export tab** (the author, 2026-11-26, with Prism's
  Export: "the screenshot tab is wider than the rest.... i think it should be accessible via the 'export' tab on the
  left like it is in prism and the export tab should have all the options"). Kind: missing feature (Prism's export;
  the design's Export). Owner: EXPORT (next after the current batch). Done when: one Export view in the panel's width
  from the rail (Image & animation with the preview and crop, Camera, Session & state, Upload to the state server,
  Geometry, Models: Prism's sections, v5's export options), the toolbar's camera and mod+E opening it; tests; looked
  at in the pane.

CLIPPING (`41c44122e`):

- **Clipping is two choices** (the author, 2026-11-26, at Selection › Clipping, "Clip to it" / "Keep it whole":
  "clipping was also a lot more sophisticated in Prism"). Kind: missing feature (Prism's clipping; v5's clip objects).
  Owner: CLIPPING. Done when: Prism's cuts (shapes, editor, settings, ghost, keep whole), 3D handles and drawings in
  Struct*, through the clipping feature's commands; tests; looked at in the pane.
- **An active tool shows nothing** (the orchestrator, 2026-11-26, checking the author's "Measure on the canvas"
  report on a fresh Storybook: `tool.set` ran, nothing on the stage says the canvas now measures, nor how to stop).
  The author's loader error itself was the orchestrator's: the LAYERS worktree's Storybook was stopped and the
  worktree removed under the open tab. Kind: missing design (interaction.md › a tool). Owner: CLIPPING (its handles
  are the second tool). Done when: one stage chip for the active tool (its name, what to click, the picks so far,
  Esc / Done), shared by measure, clip and move; tests; looked at in the pane.

clipNear (cherry-picked from EXPORT, `0b52f8c05`):

- **origin/master merged (`dcc3dba7c`): `cameraClipping.near` to support** (the author, 2026-11-26: "it adds
  camera.clipNear, which we will need to support as well"). The canvas card's v5-parity test caught it
  (`clipping.near` has no row). Owner: EXPORT's agent, one commit cherry-picked onto `struct-viewer`.

QA-LAYOUT (`f01bc700a`):

- **Show as's strip cuts its options** (the author, 2026-11-26: "show as also broken. seems like we need better rules
  for these in general"). Kind: look (rules). Owner: QA-LAYOUT. Done when: the layout rules in the visual-language
  spec, a Chrome check over every story at two widths and both themes, its findings fixed in shared patterns.
- **A wrapped strip leaves one option alone and centred; picks reorder by arrows only** (the author, 2026-11-26, at
  Measure after LAYERS: "this should obviously get drag and drop reorder", "the measure is broken too .. with the
  'plane' position"). Kind: look (rules). Owner: QA-LAYOUT (added). Done when: a strip's overflow rule with a
  deliberate shape (an even grid or a select), one reorder pattern (grip, drag, keys) for every reorderable list; the
  check catches a lone centred segment; tests.
- **"Measure on the canvas" says where, not what** (the author, 2026-11-26: "i don't know what 'measure on the canvas'
  is supposed to mean"). Kind: words. Owner: QA-LAYOUT (added). Done when: the button names the action ("Pick atoms
  in 3D…"), Words' rule (a button names what happens next), the viewer's labels swept.
- **`pnpm check:layout`** (the author, 2026-11-26: "add the layout check as pnpm check:layout too"). Owner: the
  orchestrator at QA-LAYOUT's merge (the root manifest).

FOCUS (`399ac09e3`):

- **Focus belongs in Scene** (the author, 2026-11-26, at the Selection panel's Focus section: "the focus should be part
  of the 'scene' ... to have a 'focus' category there"). The design had no Focus panel. Kind: design change (v5's
  Focus controls). Owner: FOCUS. Done when: Scene has a Focus group (what can be focused, the focused part, Unfocus,
  Keep this view), the focus look's v5 options in the inspector, views.md amended; tests; looked at in the pane.

QA-FIDELITY (`710961cd3`):

- **Download density: no default id, and the download fails** (the author, 2026-11-26, two screenshots: Id empty;
  with `1tqn`, an error naming `https://www.ebi.ac.uk/pdbe/densitie…`). Causes (the orchestrator, in the pane): the
  well has no v5 example id; the stories run the plugin under `embeddedSecurityDefaults`, refusing `www.ebi.ac.uk`
  before any request, with no way to allow it. Kind: bug and fidelity. Owner: QA-FIDELITY. Done when: v5's defaults
  and URLs compared by a table test, each action run end to end on recorded fetches, the stories on the app's policy,
  a refused host offering Allow once; looked at in the app with live data.

LAYERS (`55e374283`):

- **An applied layer's row reads as bare text** (the author, 2026-11-26, screenshot of Selection › Color: "1CBS A:7
  #edc948", no swatch drawn, no way to change it: "the UI for the 'currently selected item' should look well, allow to
  change the color etc."). Kind: look and missing feature. Owner: LAYERS. Done when: an applied layer's row is one
  `@molstar/ui` pattern (its color as ui's swatch opening the picker, its value editable through
  `representation.update-layer`, remove and reorder visible), used by the Selection panel and Styles' layers; tests;
  looked at in the pane.
- **The Selection panel's sections: paddings and overflows** (the author, 2026-11-26, three screenshots: "broken UI on
  all"): bodies flush to the card's edge while headers are padded, forms indented apart from their labels, Segmented
  strips cutting their last option. Kind: look (a shared pattern). Owner: LAYERS (added). Done when: one section-body
  inset in `@molstar/ui` for header, strips, swatches, forms and footer; Segmented's overflow rule; every section looked
  at in the pane.
- **Measure shows a count, not the picks** (the author, 2026-11-26: "'measure' requires selection history for angle,
  etc ... seems a gap in our designs?"). The design has the history (F-SEL-12, EC-90); the view shows only a count and
  no reason. Kind: missing feature (v5's Measurements list). Owner: LAYERS (added). Done when: the picks listed in order
  with remove and reorder, the reason on a greyed kind, residue picks measured as v5 (centroids); tests.

LOOKS (`e4242e9cc`):

- **LOOKS, the orchestrator's look**: a menu row's description painted over its label at a narrow menu; the Element
  Symbol legend listing the periodic table for 1CBS; the canvas card's Light list showing a raw `0xffffff`. Kind: look.
  Owner: LOOKS (second round). Done when: ui's menu row truncates; legends list what is drawn; ui's list summary shows a
  color as a swatch; tests.
- **Legends can't be toggled** (the author, 2026-11-26: "how are these legends toggleable?"). Kind: missing feature.
  Owner: LOOKS (second round). Done when: a `view.legends` command and setting, a legend folds to its title, Hide
  legends in the canvas menu; tests.
- **Legends left v5's theme help** (the author, 2026-11-26: "the legends were part of 'theme help' before ... we
  definitely need better UX for these overall"). Kind: look and fidelity. Owner: LOOKS (second round, item 5). Done
  when: a theme's description and legend wherever a theme is chosen, the corner toggled, the legend UX described end
  to end; tests.

HOVER (`e96b83180`):

- **The hover isn't drawn on the canvas** (the author, 2026-11-26, screenshot: the label card "LYS 86 · Chain A …" shows,
  the residue isn't lit). The design draws it (interaction.md › Highlight channels: the `hover` channel through the
  engine's one highlight mark; the plugin's hover feature schedules it). Kind: bug. Owner: HOVER. Done when: the hovered
  target is lit in the viewer's canvas, a test through the engine's highlight state, looked at in the pane.
- **A click on a residue resolves to nothing** (the author, 2026-11-26, screenshot: "The target selects nothing in the
  structure" with Retry and Show after clicking LYS 86). The design focuses it in Interact mode. Kind: bug (likely the
  hover's cause). Owner: HOVER. Done when: a click on a residue runs its command with a target resolving to it, a test.
- **The hover label's place: beside the pointer or in a corner, configurable** (the author, 2026-11-26: "we should support
  position at cursor and at bottom right like it was in V5, configurable"). Kind: missing feature (v5's fidelity). Owner:
  HOVER. Done when: a viewer spec option places the label beside the pointer or in the bottom right (v5's), with the
  design's top right kept as a choice; the bottom right the default (the author: "bottom right the default, cursor
  optional"); views.md's Over the canvas line amended; tests.

FIDELITY (`1c417d861`):

- **A panel's header is not centred on the rail's row** (the author, 2026-11-26, screenshots of Scene's header: the
  title and ✕ sit above the rail icon's centre line). Kind: look. Owner: FIDELITY. Done when: the shell's panel header
  is one `@molstar/ui` pattern whose row height and centre match the rail's, used by every view, with a test of the
  shared tokens; looked at in the pane.
- **Home's Download structure lost v5's details** (the author, 2026-11-26, against v5's "PDB Id(s) 1tqn, Server PDBe,
  Variant Updated (bcif)"). v5's `DownloadStructure` (`packages/plugin/core/src/state/actions/structure.ts`): per source
  an example id, a labelled id field with its description, the server with its variant, encodings (PDB-IHM, AlphaFold
  DB), SWISS-MODEL, PubChem, URL with format, the options (as trajectory, …). Built: a Server select only, an empty id;
  `data.load-entry` has no variant or encoding. Kind: missing design (fidelity). Owner: FIDELITY. Done when: every v5
  load action's params reachable from Home and the plugin's commands, field by field, with tests.

- **The inspector's header scrolls away with its body** (the author, 2026-11-26, screenshots of Scene's inspector:
  "the header should stay in place. again a 'common' rule"). Kind: look. Owner: FIDELITY. Done when: `@molstar/ui`
  gives a header-and-scrolling-body pattern (the header pinned, the body scrolling under it) used by panels, sections
  and the inspector; a test of its structure; looked at in the pane.
- **A Uniform color's swatch draws empty** (the orchestrator, from the author's same screenshot: Color "Uniform",
  value 204, 204, 204, the picked swatch dark and empty). Kind: bug. Owner: FIDELITY. Done when: the quick section's
  swatch for a uniform theme shows its value, with a test.
- **The Uniform swatch's second press opens no picker** (the author, 2026-11-26: "clicking the uniform color swatch 2nd
  time should bring up the color selection palette"). Kind: missing feature (ui's `ColorTile` has it; not wired).
  Owner: FIDELITY. Done when: the second press on a picked Uniform swatch opens the picker, a pick is one undo step,
  as the swatches' common behaviour; tests.

FIX stage A (`28f25d29f`):

- **1CBS draws as sticks, not the default look** (the orchestrator's look at SHELL's merge, 2026-11-26,
  `Struct*/Viewer/Viewer/Default`; reproduced in the pane; cause found by SHELL). The plugin's `auto` preset
  (`packages/struct/plugin/src/features/look/presets.ts` ~249) inverts the engine's medium-size branch: the engine
  picks polymer-and-ligand when residues ÷ gaps > 3 (infinite with no gaps); the port only when
  `polymerGaps > 0 && residues/gaps < gapRatio`, so 1CBS (137 residues, no gaps) falls to atomic detail. Kind: bug
  (blocks Gate 3's core tasks). Done when: a test that 1CBS's auto preset is polymer-and-ligand, and the gap rule
  matches the engine's on both sides of the ratio.
- **Settle in a page that draws no frames** (slice-1's carried): a paused clock settles without a frame,
  `struct.plugin.clock-paused` once until a settle sees the clock running.
- **MolViewSpec stories at phone width** (slice-1's carried): the panel stacks under the canvas below 600 px.
- **`check:workspace`'s export check in a fresh worktree** (slice-1's carried): reads sources where `lib/` is unbuilt;
  `registry-compare` and `composition-check` still read built `lib/` (the TODO).
