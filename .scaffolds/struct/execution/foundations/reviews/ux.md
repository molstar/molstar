# Struct* Viewer drafts: UX review (the person using it, edge cases, custom UI)

Reviewer lens: a product designer and a scientist who uses a molecular viewer daily. Read: drafts README, ux-principles,
views, features, edge-cases, interaction, commands (params, menu, keys, parameter UI), presets (auto rule), themes
(previews, defaults), canvas (camera, image path, defaults), extensions (places, PAE, interactions, volseg), composition
(viewer spec, custom UI), selection (focus), events (hover); the author's README; `@molstar/ui` component list;
the shared UI principles.

Severity: **blocks-review** (fix or decide before the gate), **should-fix** (before the slice that builds it), **nit**.

## A. Interaction grammar

### A1. The live selection is easy to lose and cannot be recovered (blocks-review)
- **Drafts**: ux-principles §2, §4 and matrix ("click empty space clears the selection"); commands.md keys (Escape on
  the canvas = `selection.clear`); selection.md (live selection never undone); EC-77.
- **Issue**: three cheap gestures clear a selection the person may have built over minutes (Shift/Cmd-clicks, a query):
  a click on empty space in Select mode (including a rotate-drag that barely moved), Escape with the canvas focused
  (people press Escape to dismiss things, and the Escape ladder hands focus back to the canvas), and a plain click
  that replaces instead of adding. Selection is deliberately not an undo step, and nothing else brings it back.
- **Why it matters**: losing a 40-residue hand selection is the most common frustration in molecular viewers; "Undo
  instead of confirmation" (§4) is broken for exactly the thing people build by hand.
- **Suggestion**: keep the selection out of the document undo but give it its own back: a bounded selection history
  (`selection.back`, the selection bar's summary menu "Previous selection"), and a toast "Selection cleared · Restore"
  (the toast-with-action addition already proposed) after any clear that dropped more than N items. Specify a drag
  threshold (px and ms) below which a press is a click, and above which it never clears. Consider making a click on
  empty space *not* clear by default (Escape and the bar's ✕ clear), as the band's Escape already differs.

### A2. One grammar, but the drafts disagree on the gestures (blocks-review)
- **Drafts**: features.md F-SEL-3 ("Shift+click adds; Shift+click a second residue selects everything between") vs the
  ux-principles matrix (Shift+click extends, Cmd/Ctrl+click adds or removes); matrix row clicks; command ids.
- **Issue**:
  - Shift+click has two meanings across drafts; "everything between" in 3D is undefined across chains, structures, or a
    ligand and a residue.
  - A row click means five different things: a scene row picks for the inspector (and "never touches the selection",
    §2), an entity/chain row "opens it in the tree", a style-layer row *selects its target*, a measurement row *selects
    its points*, a snapshot row *applies the snapshot* (changes the scene). The principle "objects and atoms are told
    apart" is broken by two of the five.
  - Command ids differ between drafts for the same gesture: `select.set` / `selection.set`, `measure.visibility` /
    `measurement.set-visibility`, `contents.visibility` / `contents.set-visibility`, `structure.assembly` /
    `structure.set-assembly`, `*.visibility` vs `component.set-visibility` used on a structure in the custom-UI mock.
- **Why it matters**: the matrix is the contract a lane builds and a test names; a person learns one meaning for click
  on a row and is surprised (a snapshot row click replaces the scene they were editing).
- **Suggestion**: one rule for every list row: click picks (shows its detail/editor), double-click focuses, the row's
  menu or a visible button does the verb (Select, Apply). Snapshot rows: click picks, Enter / ▶ applies. Fix F-SEL-3 to
  the matrix; define "between" (same chain in sequence order; else it adds). One id table, checked by a lint over the
  drafts.

### A3. Interact mode (the default) has no way to select or to reach a context menu on the canvas (should-fix)
- **Drafts**: matrix, Interact row (select, extend, add, menu all "—"); F-SEL-1; Selection's empty state "Turn on Select
  and click".
- **Issue**: in the default mode the canvas can only focus. The sequence band always selects, so the same click means
  "select" above the canvas and "focus" on it. A new user who opens Selection is told to find a mode switch first.
  There is no right-click menu on an atom in the default mode (`@molstar/ui` has a context-menu component).
- **Why it matters**: modes are the classic source of "it ignored my click"; the tension is acknowledged but the cheap
  mitigations are not taken.
- **Suggestion**: in Interact mode, Shift/Cmd+click still select (extend / add-remove) so selecting never needs the
  mode; right-click on an atom opens the atom's menu (Select, Focus, Color, Show as, Hide, Measure from here, extension
  rows) in both modes; give the mode toggle and the picking level keys (none are in the default keymap). Keep the
  two-mode decision, but mock and play these in `Mocks/Grammar` with novices before the gate.

### A4. Camera loss by accident, and a hidden side effect (should-fix)
- **Drafts**: matrix (right-click empty space resets the camera in Interact mode; Escape in the band clears "and resets
  the camera once"); EC-76; camera never undone.
- **Issue**: a two-finger tap on a Mac trackpad is a right-click: one stray tap throws away a carefully set view with no
  way back. EC-76's camera reset is exactly what §2 forbids ("never silently does something else").
- **Suggestion**: right-click on empty space opens a small canvas menu (Reset camera, Orient, Clear selection, Paste
  camera) instead of acting; drop EC-76's reset; add a short camera history (`camera.back`, Alt+←), as focus has.

### A5. Focus, the default click's result, is never saved (blocks-review)
- **Drafts**: selection.md Focus ("never saved", snapshots keep the camera, not focus); EC-186 (snapshots naming a focus,
  contradicting it); F-FOCUS-1.
- **Issue**: the default click on a ligand gives the view people most want to keep (the pocket: surroundings, contacts,
  dimming). Saving a session or a snapshot keeps the camera but not what is drawn, so the recipient sees the camera
  aimed at a ligand with none of its surroundings.
- **Why it matters**: "what you see is what you save" is the basic promise of save and share; this will be reported
  as a bug.
- **Suggestion**: keep focus transient but add "Keep this view" on the selection bar while focused (makes a component
  "Surroundings of REA 200" with the focus look, and an interactions node) and have Add snapshot / Save warn
  "Focus is not saved: keep it as a component?" with one click. Fix EC-186 to match.

### A6. Smaller grammar points (nit to should-fix)
- EC-79: hover and clicks "ignored" while busy: show the busy state at the pointer; a silently dropped click feels broken
  (should-fix).
- Arrow keys on the canvas step snapshots; with a trajectory loaded people expect frames (nit: frames when a frame row
  exists, snapshots otherwise, said in Help).
- The Sequence node's eye means "the band follows it", not visibility; an overloaded eye (nit: a "Follow" pin).
- `history.limit` of 10 steps is short for a working session of style tweaks (should-fix: a memory budget, with the
  count as a cap of 50).
- Escape ladder on the canvas runs `selection.clear` then `focus.clear`; with A1 fixed this is fine.

## B. The core tasks, counted

| Task | Fastest pointer path today | Steps | Notes |
|---|---|---|---|
| Open a PDB id | Home (open at start) → type → Enter | 2 | good; embedded: ⌘K "load 1cbs" (3) |
| Color a chain | mode menu → Chain level → click chain → bar menu → More in Selection → Style → Color → swatch | ~8 | palette "Color A red" is 3 but needs the syntax; chain row menu has no Color |
| Ligand surroundings | click the ligand (Interact) | 1 | excellent, but not saved (A5) |
| Measure a distance | mode menu → Atom level → click → Cmd+click (not Shift: A2) → Selection tab → Measure → Distance | ~7 | the "measure tool" in interaction.md has no UI |
| Make a figure | Export → size → (transparent) → Download | 3–4 | preview small, no legend, no print size (B3) |
| Save and share | Export → Session & state → Save → send the file | 3 + mail | no ⌘S, no link |

### B1. Color, show as, hide are too far from the selection (should-fix)
- **Drafts**: views.md selection bar (Focus, Show in Scene, Make a component, Clip…, More), Entities/chain row menu
  (Select, Focus, Make a component); matrix "hide: no, hide a component or entity".
- **Suggestion**: the selection bar carries Color (swatches + "by…"), Show as, Hide (a layer kind "hidden", like
  transparency) beside Focus; chain and entity row menus get Color and Show as. "Hide these atoms" is a top-five
  operation and must not require making a component.

### B2. Measuring needs a tool, not a selection side trip (should-fix)
- **Drafts**: interaction.md ("click with the measure tool", element level), F-MEAS-1 (points from the selection's
  additions), views.md Measure section.
- **Issue**: the measure points come from the selection at the current picking level (residue by default), so the
  sketch "1 CYS 442 SG" cannot happen without first switching to atoms; the tool the granularity table names is not
  designed anywhere.
- **Suggestion**: a Measure tool on the toolbar (a mode with its own badge, picks atoms, click-click shows the distance
  live, Escape ends), feeding the same `measurement.*` commands; the Selection section stays for measuring an existing
  selection.

### B3. Figures and sharing (should-fix)
- **Drafts**: views.md Export, canvas.md image path, F-EXPORT-*, commands keys.
- **Issue**: the preview lives in a ~340 px card (acknowledged tension); no color legend overlay in the image (only axes
  and scale) though legends exist (F-REPR-7, `@molstar/ui` legend); sizes in pixels only (journals ask for mm/inches at
  DPI); Save session is inside the Export card; no mod+S / mod+O; no share link.
- **Suggestion**: use the canvas itself as the preview (frame and crop box over the stage, the card holding settings);
  `overlays.legend` (placed, from the themes in view); a "Print size" option (width in mm or inches × DPI); mod+S saves,
  mod+O opens; Save/Open also on Home; a "Copy link" for the simple case (entry ids + preset + camera as URL params,
  MolViewSpec when it ships).

## C. Edge cases missing or wrong

| # | Case | What is missing | Severity |
|---|---|---|---|
| C1 | Alternate locations | No rule for drawing (which alt-loc by default), labels ("A ALA 12 alt B"), selecting one alt-loc, or switching; only scene-model mentions ambiguity | should-fix |
| C2 | No polymer (a ligand, a CCD entry, an SDF) | Only "no band" (EC-44). Picking at residue level picks the whole molecule, so atoms cannot be picked or measured by default | should-fix: granularity `auto` (element when the structure has no polymer or is small) |
| C3 | NMR ensembles and 5,000-frame MD | Frames vs structures is a load option (F-TRAJ-5) with no default; no "show all models superposed" (the standard NMR view); scrub cost with selection remapping per frame | should-fix: by count (≤ `ensemble.maxOverlay` models: overlay option on the frame row) |
| C4 | Mesoscale, 100k chains | The band shows a 2,000–100,000-chain structure's sequence (EC-125 lights whole chains); default should be no band and an entity list; Show all (100,000) in a virtual tree needs search-first | should-fix |
| C5 | Several structures and the band | Which structure the band follows and how to switch from the band itself (a chip "1CBS ▾") | should-fix |
| C6 | Network | Offline at start (Home's Download greyed with reason), a slow download (bytes and Cancel), a hanging request (timeout parameter), a source down (offer the mirror: RCSB ↔ PDBe) | should-fix |
| C7 | Huge volume | A 1–2 GB map from a file: refusal or downsampling before reading (size known from the header), histogram cost, default level for EM vs X-ray maps (σ vs absolute) | should-fix |
| C8 | Phone landscape | Compact is by width only: 844 × 390 gets the desktop layout with a docked panel on a 390 px tall screen | should-fix: compact also below a height and for `pointer: coarse` |
| C9 | Touch selection | Shift and Cmd do not exist: extend and add/remove have no touch gesture; long-press is the hover label, so there is no touch context menu | should-fix: the shared mode (Replace/Add/Remove) as a segmented control on the selection bar on touch; hold then lift shows a menu |
| C10 | Screen readers, keyboard | No keyboard "hover" (a focused row or band residue should light 3D and announce like hover); selection changes announced; no keys for mode, level, measure | should-fix |
| C11 | RTL and locale | EC-286 strips bidi overrides (right) but legit RTL names need `dir=auto`/isolation so "A 120" stays readable; numbers formatted "3,624" with no locale rule | nit |
| C12 | Non-atom picks | Volume segments, meshes, shapes, particles: what hover, select and the label mean for them (targets are atom-based) | should-fix |
| C13 | Undo while a camera spin plays | EC-130 disables Undo while any animation plays; with spin on, Undo is never available | nit: a camera-only animation does not block undo |
| C14 | WebGL/WebGPU unavailable entirely | EC-247 covers loss, not "no context at start": the viewer should still load, list, and say why it cannot draw | should-fix |

## D. Custom UI inside the default viewer (the author's emphasis)

### D1. "One form, one editor registry" is the right core (keep)
Lookup by command → provider → field format → type, quick views, generic fallback, read-only "Edit in…", page-in-fold
past two levels: this covers representation and theme editors (PAE cut-off, NtC classes, charge sets) well.

### D2. Not enough for whole-extension UIs: missing places (should-fix, close to blocks-review)
- **Stage pane** (a docked pane beside/below the canvas, as the band is): PAE, Ramachandran, contact maps, RMSD over
  frames, volume slices need room *next to* the 3D, linked by hover. Today PAE gets a 420 × 480 "floating, movable"
  card, which contradicts the docking decision (E1) and is small for a two-chain matrix with axes.
- **Canvas overlay** (legends, color bars, a 2D annotation drawn over the canvas and into the image).
- **Tool mode** (a canvas tool that claims clicks with a badge and Escape: measure, lasso, drawing, the deferred volume
  tools): the reason volume tools are deferred is that this place is missing.
- **Atom context menu rows** (A3).
- The place list differs between extensions.md (13 places) and composition.md's closed slots / views.md (adds
  `selection`, `selection-bar`, `node-menu:<kind>`, `canvas`, `animation`, `scene.row:<kind>`, command prefixes).
  One canonical table.
- The type of a "view" is never stated (JSX DOM from `@molstar/ui/dom`? React through `@molstar/ui/react`? any
  framework via a mount function?), nor its lifecycle (mounted while visible, hidden does no updates). An extension
  author cannot start without it.

### D3. Rows and inspector at real sizes (should-fix)
- The inspector at a fixed height under the tree in one ~340 px column means two nested scroll areas on a 1280 × 800
  laptop, with a full form inside a fold. Give the inspector a splitter and a "expand to the panel" (drill-in with
  back), and mock it at 1280 × 800 with a cartoon's full options open.
- Selection sections "scroll inside" (lists inside folds inside a scrolling panel): same issue for 200 layers or 500
  measurements.

## E. Coherence of the default UI

### E1. Floating vs docked is still contradictory (blocks-review)
- features.md F-SHELL-1 ("panels float over it in glass") and F-SHELL-3 (pin; "Esc and outside clicks leave it") vs
  ux-principles §1 and views (docked, floating rejected); extensions.md cards "floating, movable" (PAE) vs views
  "cards in the panel's place". The features table is the contract tests cite; it must say the decision.

### E2. One panel at a time (should-fix, acknowledged)
- Editing a component made from the selection, or measuring while watching the scene, flips tabs. Mitigated by B1
  (verbs on the bar). Measure at the novice pass as planned.

### E3. Defaults are mostly one-liners, not pictures (should-fix)
- Stage, Scene, Inspector, Export have sketches; Selection narrow, Snapshots narrow/dark, History crowded, Settings
  crowded, the bottom sheet with an inspector open and the stage's crowded narrow corner (band + bar + status +
  trajectory + hover label at 390 px) have none. Those are where it will fail.

## F. A custom UI on the headless plugin: the 50-line panel

Writing (mentally) a host panel: structure list with eyes, chain list with a Color button, ligand list with Focus,
selection count, a Distance button, a screenshot button, a hover tooltip.

What works from the drafts: `createStructPlugin`, `attachCanvas`, `plugin.api.data.loadEntry`, `plugin.commands.run`,
`plugin.on('hover', e => e.label)`, `plugin.models.selection.summary`, `selection.set-mode`, `StructView.image`.

What is missing or inconsistent (should-fix; blocks "custom UI easily"):
1. **One read idiom**: the drafts use `models.scene.structures.subscribe(...)`, `models.scene.value.structures`, and
   `watch(models.selection.summary, ...)`. Pick one (`ReadonlyState` with `.value` and `watch`) and use it in every
   mock; say what `subscribe` returns and who disposes.
2. **Target shapes**: `'@id'` strings, `'A'`, and `{ ref, query }` objects all appear; state that every target param
   takes text or a `Target`, and show `plugin.targets.parse/print`.
3. **Contents as a model**: listing a structure's chains, entities and ligand instances reactively (for a chain list or
   a ligand picker) is only `contents.get` (a read command) and the scene panel's lazy rows. Expose
   `models.scene.contents(structureRef)` (lazy, reactive) for hosts.
4. **Reuse one default part**: a host wants the theme picker, the inspector form, the hover label or the sequence band
   in its own layout without the shell. Add `mountPart(partId, element, plugin, props?)` (or per-part exports) and an
   example story "Custom UI with the default Color by form".
5. **Results**: what `plugin.api.*` returns (the result class and code), and `StructView.image()`'s return type (Blob /
   bytes) in one code mock.
6. **The canvas chrome headless**: the hover label text, the selection bar's actions and the status line exist as
   models (`hover.label`, `selection.summary`, `log`/`tasks`), but a host-side mock that rebuilds the chrome in ~30
   lines would prove it; add it to the Custom UI story.
7. The custom-UI mock rebuilds every row on each change (losing checkbox focus): show the keyed/diffed pattern, or use
   `@molstar/ui/dom`'s list so the example teaches the right thing.

## G. Mocks: enough to validate the design at the gate?

Per-view state mocks are listed and good. Missing, and these are what the gate should play (§interactive-mocks: one
story per gesture):
- **Task flows**: the six tasks in B end to end on fake data, counting clicks (should-fix).
- **Grammar with recovery**: stray click, Escape, right-click on a trackpad, and restoring (A1, A4).
- **Touch**: tap, hold, double-tap, selection ops on the bar, the sheet with the inspector (C8, C9).
- **Keyboard-only**: load, select by target, focus, measure, export without a pointer (C10).
- **Several structures**: band switching, selection across structures, same names.
- **Extension places stand-in**: add stage pane, overlay and tool mode once agreed (D2).

## Top 10 (ranked)

1. **A1** Live selection lost by a stray click or Escape, never recoverable: add selection back + restore toast, a
   drag threshold (blocks-review).
2. **A2** Grammar contradictions: Shift+click (features vs matrix), five meanings of a row click, inconsistent command
   ids (blocks-review).
3. **E1** Floating vs docked still contradictory in features.md and extension cards (blocks-review).
4. **A5** Focus (the default click's pocket view) is not saved in sessions or snapshots: "Keep this view" + warn on
   save (blocks-review).
5. **D2** Extension places lack a stage pane (plots), canvas overlay (legends), tool mode (measure, drawing), atom
   context menu; two place lists disagree; a view's type and lifecycle unstated (should-fix, near blocks).
6. **F** Custom UI not yet easy: one read idiom, one target shape, contents as a model, mount a single default part,
   typed results (should-fix).
7. **B1/B2** Color a chain ~8 steps, measure ~7 with an undesigned measure tool: Color/Show as/Hide on the selection
   bar and row menus, a Measure tool (should-fix).
8. **A3/A4** Interact mode: Shift/Cmd+click select, an atom context menu in both modes, keys for mode and level;
   right-click resets the camera and EC-76's reset: menu instead, camera back (should-fix).
9. **C** Missing edge cases: alt-locs, no-polymer granularity, NMR overlay, mesoscale band, network offline/slow,
   huge maps, landscape phone, touch selection ops, non-atom picks, no GL at start (should-fix).
10. **B3/G** Figures and sharing: canvas-sized preview, legend overlay, print size, mod+S/mod+O, a share link; and
    task-flow, touch, keyboard and recovery mocks for the gate (should-fix).
