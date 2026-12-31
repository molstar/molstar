# Struct\* viewer: selection, looks, snapshots, export

Part of the specification indexed in [README.md](README.md).

## Selection

`views/selection/` (the `core.tab.selection` part, shown with the selection feature): what is selected on top, then what
to do with it, each action on the selection as its target. **Picks**: no Struct\* list picks many (Scene's tree and the
State tree pick one row, ui's `selectionOfOne`: Shift and Mod pick the pressed row alone); a list that comes to pick
many takes ui's `ListSelection` (selection §1) with the plugin's selection as its port. The canvas keeps its own
binding: Shift extends, Mod toggles (plugin › Events › Bindings; a canvas has no order to range over, selection §1). The
panel (its model, its sections' models and views) is a chunk loaded at its first open (`selection-tab.ts`,
`loadSelectionPanel`); the bar's words are `selection-words.ts`. `SelectionPanelModel` and `SelectionBarModel` hold
everything, with no DOM (tested in Node); the views draw them. Every action is a command run as the person's
(`viewer.run`): its result and failure are the status line's.

### In a page

The panel with no viewer around it (Hosts › Panels alone), `core.tab.selection`, and what a viewer has elsewhere for it:

- **`core.selection.mode`, `core.selection.field`** (`pick-view.tsx`): the mode of a click with its level (the toolbar's
  menu, `level-menu.ts`), not drawn where there is no canvas; the text of a selection. Both are at the panel's top, each
  until the page mounts it in an element of its own (`PanelHost.apart`), and back when that goes. A viewer has neither:
  its toolbar and its command menu are these. Why: a page has no ⌘K, and a field in the viewer's panel would be a second
  place for one thing.
- **The field** takes what `selection.set { target }` takes: Enter or Go replaces, Add and Subtract beside it ("Go", as
  Select beside it is a click's mode). Its example is of the structure there. Its answer is under it, the refusal with
  its place in the text, and not in the line too (a `quiet` run); the text stays, and typing on or another selection
  takes the answer away. The answer's place is kept, two lines that scroll (three for a finger): the page under it does
  not move.
- **With nothing selected** the panel says what works now: "Type what to select." with no canvas, "Click the structure
  to pick, or type what to select." in Select, "Clicks focus now. Choose Select to pick …" in Interact (the first
  sentence with Focus only).
- **`core.frame.selection-bar`**: the stage's bar and its Restore, with no stage: centered in its element, which may lie
  over the picture with `pointer-events: none` (only the bar takes presses). Color and Show as are drawn while the panel
  is mounted, or where the page's `open` takes them.
- **Kept by the `ui`** (`shared`), so a panel mounted again is as it was: the sections open, the text, the bar's
  Restore.
- **Left out: Queries**, the tab's `actions`: it opens the viewer's command menu, which a page has not. The field reads
  the same words.

### Panel

- **Queries** (the tab's header, `views/selection/selection-queries.tsx`; the part's `actions`): a labelled button that
  opens the command menu on the Select group (`view.open-commands { group: 'select' }`): v5's selection queries by
  category (Type, Structure, Rings and bridges, Amino acid, Nucleotide, Element, Manipulate, each part's keywords under
  its title; plugin › Commands › Generated), By chain, By entity, the shared Mode (Replace, Add, Subtract, Intersect).
  In the start bundle with the header (a label and a press). Why: v5's panel offered its queries in its own menu; the
  command menu is where every command lives, and the header reaches it in one press (the authors: "we have lost the
  selection queries").
- **The summary** (F-SEL-11): where, then how many, by kind (the plugin's words, plugin › Selection, Words: "A 10–17 · 8
  residues", "ALA 23 A (8 atoms)", "A 10–11 · 2 residues · 14 volume cells · 1 shape", `models.selection.summary`), a
  line per structure ("1CBS · A 10–17 · 8 residues", the part's `words`, made only for the lines shown and when read)
  then per node of another kind ("blob · 14 volume cells"), the first `viewerSpec.selection.summary.namedStructures` (3)
  named, "and N more structures" (EC-72); Focus (`focus.set` of the selection), Clear, and its menu (…). Under it, with
  a selection or without, **its row** (a toolbar, "Selection actions"): Select all, Invert, Expand to ▾ (residue, chain,
  entity, structure), Around ▾ (3, 5, 8 Å), each a button, the two menus greyed with "Select something first" while
  nothing is selected. The menu (…) holds what is kept rather than done: Previous selection, History
  (`selection.restore { index }`), Named selections (each Apply, Remove), Save as… (a name row: `selection.save-named`,
  the summary as the name to type over); then, apart, Subtract from every component (v5's: `component.modify` of each
  component of its structures, one group, one step; in the menu because it edits the components, not the selection). Why
  a row: the common actions seen, not found behind one button (the author: the "…" "carries quite a lot of weight"); the
  body stays the sections. v5's Set/Add/Remove/Intersect by query and its residue-list helper are the command menu's
  Select group (its shared mode, a query or an address list in the target field).
- **Empty**: the hint by mode: Interact "Clicks on the canvas focus now. …" with **Switch to Select**
  (`selection.set-mode`; named for what happens next, Visual language › Words), Select "Click to add, click again to
  remove, Shift+click a range; or type a target (⌘K)." with the menu (the Select mode's clicks, plugin › Events ›
  Bindings).
- **Shift, one gesture everywhere** (plugin › Selection, The Shift gesture is one): the viewer tells the plugin when
  Shift is held or let go over it (focused or under the pointer, never a key from a field; let go or the window left
  ends it: `hover.shift`), so the canvas, the band and any row light what a Shift+click would add (the span from the
  last pick to the hovered atoms) and the click extends to it; the band's click is the canvas's gesture (the sequence
  runtime's side `pick`, through the pointer bindings), so Shift extends there as on the canvas.
- **The sections**, in order, one open at a time (`viewerSpec.selection.oneOpen`, on; off: each opens and folds on its
  own), each with one Apply (`ActionFooter`) greyed with its reason (EC-70: "Select something first"; a command not
  composed: "… is not available here", true in a page without a viewer too); Measure has none (its kinds' rows are its
  actions):
  - **Color, transparency, glow**: Kind (a select: Color, Transparency, Glow, Material; four names, one long, wrapped
    one alone as a strip, ui's styles §5), on one label column with its forms; Color's swatches (a data palette and a
    color the person sets in the picker, one line of nine at a docked panel's width); an amount (0–1) or a material
    (metalness, roughness, bumpiness). Apply: Color `representation.color { target: 'selection', color }`, the others
    `representation.add-layer { kind, value }`, on the representation types picked (`types`, v5's "representations":
    every registered type by its name, read once from a representation's form by `scene.read-node`; the representations
    field, ui's params §3, its `everyChosen` "All representations": none or every one is that and sends none, so a type
    registered later is on too); Reset (v5's Reset color, Reset material) the kind's `clear`. An Apply shows at once:
    the status line says what was colored ("Colored A 10–17 · 8 residues") with Undo, and the selection's mark turns to
    an outline (plugin › Selection › Marks) so the color reads while the selection stays. Below, the layers of the
    selection's structures (every current one with nothing selected) as the layer list (Layer row,
    [layer-row.md](layer-row.md); `SelectionPanelModel.layerList`): each row's value is its picture or control and edits
    in place: a pick in the swatch's picker or a change of an amount runs `representation.update-layer { ref, value }`
    (a drag one gesture, one step: `viewer.run`'s `gesture`, a text unique to the press that ends when another command
    runs (the list calls no `endGesture`); the command coalesces), the grip's drag or arrows
    `representation.move-layer { ref, to }` (the place among the structure's layers), Remove always shown
    (`representation.remove-layer`), Clear all (`representation.clear-layers` per structure, one group: one step). A
    layer keeps each structure's own part of the selection and says where it is (plugin › Themes › Layers). The wiggle
    layer (v5's) is the looks lane's.
  - **Show as** (one card with Make a component, mocks › Show as): Type (a select of the common types; None only for a
    New component), Action (a select: Add beside what is shown, Replace it: `replace: true`, New component), for a New
    component its Name (the selection's words for a name, `nameOf`: the summary's `name`, the first range, "…" where
    more follow, never "+N more"; followed until typed over; empty: "Name the component"); one Apply named for what
    happens (Add, Replace, Make component): `representation.set { target: 'selection', type }`, or
    `component.add { label }` / `representation.set { type, label }` (one step). A muted hint: a removal is Scene's
    (Open Scene). The selection bar's Show as opens this card.
  - **Measure and label** (its own model and body, `measure-model.ts`, `measure-view.tsx`; no Apply: a kind's row is the
    action; the section the bar): **Points**, its header saying how many and that the last ones are measured, and the
    measure tool's toggle (the pointer's icon, "Pick points on the canvas · Esc stops", pressed while the tool is on:
    `tool.set { tool: 'measure' }` at its last kind, a press again `tool.clear`; the toolbar's More › Measure is the
    same tool). Each point is a selection's addition, in the order picked (F-SEL-12), its number in the icon slot, its
    name (the selection model's `nameOf`: "CA · ARG 111 [108 sequence] · A", "REA 200 · A [B in the file]": the person's
    numbering first, the other where they differ) and its structure; its grip (drag, or the arrows on it:
    `selection.move-addition { index, to }`; Visual language › Reordering) and Remove (`selection.remove-addition`: out
    of the picks only, the selection unchanged). None picked: how to pick (the canvas, the sequence). **Measure**: a row
    per kind (Distance, Angle, Dihedral, Label, Orientation, Plane: a `role="button"` row, Enter or Space), saying what
    it takes: "points 2–3" (the last ones, as `measurement.add` takes them), "of the selection"; greyed with why it
    cannot yet ("needs 4 points", its tooltip "A dihedral needs 4 points, 2 picked"; "needs a selection"); a click adds
    it at once (`measurement.add { kind }`, one step; a part is a point at its center, as v5). Why rows and not a strip
    with Add: the author ("click the type of measurement and it directly adds it"), each saying what it will take.
    **Added** (`measurement.list`, read again on the scene's roots and each step): a row each, its kind's icon, the kind
    and value ("Distance 3.81 Å", "Angle 109.47°"), its points' names; its eye (`measurement.set-visibility`, Scene's
    `Eye`: "Visibility of Distance 3.81 Å", pressed while shown; shown while hidden); its "…" (named for what it holds,
    "More: options, hide, focus, select, remove"): Options (the measurement's own, v5's per-measurement params, under
    the row: Label (text), Unit, Text color, Text size, Line color or Color, Line width, an orientation's and a plane's
    Size; each change one `measurement.set-options { ref, values }`, each row's edit a transaction
    (`measurement:<ref>/<key>`): a slider's drag one step; the form follows an undo), Hide or Show (a command, so its
    words an action; the eye a toggle), Focus (`camera.frame` of its points' atoms), Select its points (v5's:
    `selection.set` of them), Remove (`measurement.remove`). "Options for every measurement" folds v5's two (distance
    unit, text color: each change one `measurement.set-options`).
  - **Clipping** (its own model and body, `clipping-model.ts`, `clipping-view.tsx`; no Apply: its actions make the cut;
    not there without the plugin's `Clipping`; a plugin without `Tools` reads as no tool on, `tool-of.ts`). Built from
    the core tasks (a ligand's pocket, a slab through an assembly, a volume's inside, the front half off for a figure),
    each in the fewest presses. **Cut** (the mock `clipping-cut--cut`): the shape chosen once (the strip: Plane, Sphere,
    Box, Cylinder, Cone; plane at first), then where it goes as actions (ui's `ActionToolbar`, labelled, each greyed
    with why and its tooltip what it makes for the shape): Through the middle (through the selection's center facing the
    viewer, or the middle with nothing selected: `clipping.add`; a plane cuts the front away, a box is the slab,
    `place: 'slab'`, 12 Å deep or holding a small selection), Around the selection (`place: 'around'` with the shape:
    keeping what is within 6 Å of the selection; needs a selection and a closed shape: a plane has no inside), Draw
    (pressed while armed; a second press disarms). An added cut keeps its shape: its editor has no shape switch (another
    shape is another cut; `clipping.update { shape }` stays an agent's). Why: the presets only pre-picked a shape that
    each cut then offered to switch (the author, 2026-11-30). **Draw** (the mock `clipping-cut--draw`): the draw tool
    (`clip-draw`, its args the shape and what `clipping.add` takes) is on while armed, a tool of the stage
    (`clip-draw.tsx`; ui stage §3.4): a press is its (a mouse's, a finger's, a pen's), the camera's while Space is held;
    the wheel between drags, a pinch, a right press and the hover stay the canvas's (a drag holds the camera still); a
    crosshair cursor; press and drag draw the outline dashed (a box the rectangle, a sphere, cylinder and cone a circle
    from the press, a plane the line and an arrow to the side cut away), what will be cut away dimmed; the release is
    one `clipping.add` with `drawn` (the press and the release in the canvas's CSS px: the plugin's depth pick and
    frame, plugin › Tools › Clipping), one step, then the cut's handles (the clip tool on it, which disarms Draw: one
    cut a press). A press within the click slop makes nothing and stays armed; Esc cancels a drag first, then the tool.
    **New cuts** (a fold while something is selected; its meta what differs): Representations, what they go through (the
    types the selection is drawn as, by the registry's names, `clipping.representations`' `typeLabel`; the
    representations field, ui's params §3; every one at first; none: "needs a type to cut"; shown past one type; its
    form made again only when the types change, so an open checklist stays open) and Keep whole (a switch on the
    section's value column; on by default only for a small selection, up to `config.clipping.keepWholeMaxAtoms` (300: a
    ligand, a few residues), off for a larger one (a chain kept whole leaves the cut nothing to cut, and costs a loci
    pass); set again when the selection changes, the switch overriding it until then; never sent for Around the
    selection, which keeps its inside already; Through the middle's hint says ", the selection kept whole" while on).
    Why actions, not + Add then edit: each core task was four to six presses (add, shape, flip, sizes); now one or two.
    One active cut: the clip tool's (`tool.set { tool: 'clip' }`: its handles shown, the active tool's chip), its editor
    open; an action and Scene's Clip this… (a plane through what the row draws) and Slab through this… (`place: 'slab'`)
    make theirs active, a row's name toggles it. **The handles live with the section**: the clip tool is on only while
    the section is shown (its body's activity: open, its panel showing, its tab on; `ClippingSectionModel.setShown`).
    Folded, another section opened, another tab, the panel closed or Expand: the tool ends (`tool.clear`), the cut
    stays; shown again, the cut active before gets its handles back unless another tool is on or the cut is gone (the
    cuts read again first: one removed or undone while hidden never comes back). The calls run one at a time, each to
    the latest shown state (a show arriving during a hide's clear is not lost). Esc, Done or another tool while shown is
    the person's end: nothing comes back. The clip tool turned on while the section is hidden (a command) opens it
    (`view.show-section`). Why: handles left over a canvas whose editor is closed claim its clicks with nothing saying
    why. **Cuts**: a row each, keyed by its ref (the list is the refs: a row's own edits never make it again, so its
    editor and its slider stay under the pointer), reading `models.clipping.cuts` (committed ⊕ pending: a value being
    dragged shows in the row, the handles and every reader at once), the shape's icon and name ("Plane 1"), what it cuts
    (a count past three; a measurement named once with its value, "Distance 3.81 Å"), Options (its editor), remove (the
    active one's tool ends first), shown always (a list's row: ui styles §8.5). The editor: cut away the other side (or
    the outside: an action inside the editor's padding), its one size unfolded (a sphere's and a cylinder's diameter,
    the others in proportion; a box's depth; a cone's half-angle; a plane none: a slider), its Representations on the
    same label column (what it cuts through: every representation by its name, the representations field: one
    transaction from open to close, `clipping.update { representations }` at close, one step; None mid-choice shown,
    refused at close with its reason beside the field, a cut keeps one, EC-97, nothing sent and the field put back),
    then folds closed at first: Kept whole (keep the selection, cut them again), Position and size (a box's and an
    ellipsoid's up, twist and three sizes, a cylinder's axis, twist, two diameters and height, a cone's axis and
    half-angle); then **Show the plane** (a `SwitchRow` named by the shape, "Show the sphere": drawn in the scene,
    `clipping.show-cut`; the author: "the 'draw it in the scene' control to be option in the options instead so it's
    more obvious?") and In the scene (while drawn: the drawing's options). **Every edit is a transaction** (ui commands
    §4.8, params §2–4): the editor's forms are made once per cut and shape, kept while the cut is, and loaded in place
    from `models.clipping.cuts`; each row's edit is `models.clipping.edit(ref, field)` (`cut:<ref>/<field>`: a form path
    is a cut field or a part of one, a cylinder's diameter, height and across the scale's three, the one size the scale
    with the others kept in proportion to the press's, a drawing's option `drawing` through `clipping.show-cut`): a
    slider's drag live, one step at its release, the same element throughout; a send refused rolls back with its reason.
    A Settings fold under the cuts: Cut by (pixel or instance; its meta "whole copies"), Solid surface, Fade arrow,
    Ghost and its look while on (`clipping.settings`, each field a transaction the same way; the ghost is the canvas
    look's: it stays with the section closed, a figure keeps it). The panel's reads run one at a time, the latest
    winning; its dispose awaits the one in flight. Its reads are `clipping.list`, `clipping.get-settings`,
    `clipping.representations` (reads: a refresh never closes a gesture). v5's clipping stays reachable: its clip
    objects' type, invert, position, rotation (as up and twist; `rotation` by command) and scale here, the variant in
    Settings, the camera's near, far and radius in the canvas's Clipping (Settings), an object's `transform` in the
    representation's own params (the state tree).
  - **Move** (its own model and body, `move-model.ts`, `move-view.tsx`, a chunk loaded when it first opens; no Apply:
    its numbers and handles are its actions; the bar, v5's transform reachable): the models that can be moved
    (`move.list`: the structures and their components, the shapes and volumes loaded on their own, the particle lists;
    when several, one compact picker, ui's `Select` grouped by kind, so many loaded stay one control), the one shown:
    the person's pick, else the move tool's, else the closest holding the selection (`move.closest`: a ligand's
    component, not its structure; read again as the selection changes, which drops the pick), else the first. Its row:
    its name and Move it by hand (the move tool on it: `tool.set { tool: 'move', args: { ref } }`, its handles on the
    canvas, pressed while on; its tooltip how it stops, "· Esc stops"). Its pose as numbers (`move.pose` as `move.list`
    reads it): Position (Å, where its center is), Turn axis and Turn (°, from as loaded; v5's axis and angle); the
    models are `models.move.poses` (committed ⊕ pending: a turn dragged shows in the handles and every reader at once)
    and each row's edit is a transaction on `models.move.edit(ref)` (`pose:<ref>`, `move.set`; Turn's slider live from
    press to release, one step, the same element: the body is keyed by the model's ref); the form is made once and
    loaded in place from the pose shown (an undo; a row held by a press keeps what is being edited). Reset
    (`move.reset`: back to as loaded, one step), Done while the handles are on (`tool.clear`). A picked model with the
    handles on moves them to it. v5's matrix is `move.set { matrix }`'s (the command menu). Why numbers and handles
    together: the handles place it by eye, the numbers exactly (v5's transform).
  - **Superpose** (its own model and view: `superpose-model.ts`, `superpose-view.tsx`): on one `FormGroup` (one label
    column), the method (chains by sequence or TM-align, atoms, ligands, database) a select labelled "Method" (five
    names, three of them over two words: a strip wrapped to a tall column, L3); a method that cannot be used (fewer than
    two structures; by ligands, fewer than two with a ligand) stays listed and gives Apply its reason; the Reference
    select labelled; folded under "Options" (closed, after the structures, as v5 folds them) C-alpha trace or all atoms
    (`traceOnly`: chains, TM-align, database) and by chains "Pair residues by" Sequence alignment or Residue order
    (`alignSequences`, v5's option): selects too. Its foot shows with its body (the lazy chunk), never alone. A row per
    loaded structure (EC-93): the reference first, then those moved onto it, then those left out, each with its part and
    why; five, then "Show all (N)" (EC-368). What a structure contributes is picked in a select labelled "Contributes"
    under its row, per method: by chains and TM-align, the Selection (default: "Selection · A 10–17 · 8 residues", or
    "Selection (nothing selected)", which leaves it out), each polymer chain, Leave out; by ligands the same over its
    ligand residues; the chains and ligands are the structure's Entities rows (`scene.children`), read while the section
    is open (a survey of each structure) and sent as
    `targets { <ref>: { structures: [ref], select: { node: <row> } } }`; the pick is kept per kind (chains, ligands). By
    atoms the single atoms picked (the selection's additions of one atom, in the order picked: Measure's points) per
    structure, paired by place and shown as Pairs ("CA · ILE 10 · A ↔ CA · ILE 10 · A", a dash where a structure has no
    partner); Apply sends them as `atoms { <ref>: targets }` (the plugin pairs them in that order, v5's one-atom history
    entries), greyed with "3 atoms in 1CBS, 2 in 1TQN" while the counts differ and "3 atoms per structure are needed, 2
    picked" under `config.superposition.minAtoms`. By database every loaded structure takes part by its SIFTS mapping;
    the plugin leaves out one with none and says so. The reference is a select over the structures taking part (the
    first by default: `viewerSpec.selection.superposeReference`: `first`, or `most-atoms`); fewer than two taking part:
    "Needs 2 structures with a selection or a chain picked, 1 has one". The results (`superposition.list`: the RMSD, or
    "Moved since: no longer on 1CBS" once the structure or its reference was moved) with Put back
    (`superposition.remove`). What the last run here passed over (its `warnings`) is under them until the next step. Why
    a select per structure: v5 took what each structure had selected (one chain, the atoms of its history); a select
    reaches every chain and ligand without selecting it first, and the selection stays the default.
  - Extensions' sections: the `selection-section` slot.
- **Read again** (the cuts, the superpositions: their `list` commands) after each step, an undo too (`history` events).
- **A section asked for** (`view.show-section { view, section }`: the bar's Color, "Measure…", "Clip…") opens, the
  others fold (with `oneOpen`).

- **A selection of any kind** (plugin › Selection › A selection of any kind): the sections that read atoms (Color, Show
  as, Make a component, Measure's Label, Move, Superpose) are greyed "Select atoms first (the selection is 14 volume
  cells)" when the selection holds other kinds only, and say what they use when it holds both ("Colors the 1 residue …;
  14 volume cells: not colored", a muted line atop the section's body); Focus and Clipping (Front away, Slab, Around it)
  read every part. Expand to and Around read every part (Around: the atoms within N Å of a part's bounding sphere;
  Expand to: Whole structures makes a part its whole node, the atom levels greyed with why over other kinds only).

### Bar

The stage's `selection` slot (F-SEL-10): while something is selected (any kind), ui's `SelectionBar` (status §2; GATE 2,
question 2: the bar the same in every app), made once (its actions keyed by id, its words followed in place: a new pick
keeps the focus): the summary's words, where then how many ("A 23–38 · 16 residues"; a press focuses the selection:
`focus.set`), its clear right after them (`selection.clear`; every clear of the selection, the bar's, the panel's Clear,
the canvas menu's row and the command's own icon, is `square-dashed-x`, a dashed outline crossed out: a close or a
dismissal stays `x`; the authors: an "X" for Clear read as a close), Color (the panel at Color: `view.show-section`, the
one exception to the command-menu rule), Show as (the panel at its Show as card), Hide (`representation.hide`, named as
the button's command, so it is busy while it waits), Select mode while the canvas is on Interact (a click there focuses:
the way to go on selecting), labelled buttons with no separators, then ⋯, the selection's menu (Menus: its own rows,
uncut: Focus, Make a component…, Measure…, Clip… open their section in the panel, an extension's `summary-menu` rows,
More in Selection), opened above the bar (the stage's bottom row: `side`), its first row ringed from the keyboard. A
toolbar: one Tab stop, ← → between its buttons. Its clear emptying it while it held the focus gives the focus to the
canvas (`returnFocus`: the stage's canvas box). No Narrow to: no command narrows the selection to a kind. A clear of a
selection leaves "Selection cleared" with Restore (`selection.previous`) in its place for `viewerSpec.restoreMs` (8,000
ms; a new selection ends it): a toast (ui's `StatusPill`: Restore a button with its icon, the time a ring around it,
held while the pointer or the focus is on it, `SelectionBarModel.holdRestore`), then its ✕ ("Dismiss", reached by Tab:
`dismissRestore`, the toast and its time gone; the focus in it goes to the canvas box); a press elsewhere on it does
nothing. Why the ✕: a notice with an action has one (ui status §1; the authors: "would work with toasts with undo as
well"), and Restore stays safe from a stray click. Color, Show as and Hide read atoms: over other kinds only they are
greyed "Select atoms first (the selection is 1 volume cell)" (`SelectionBarModel.atoms`), beside other kinds the
sentence saying what they act on ("Color the 1 residue …; leaves 1 volume cell as is") is their accessible description
and tip, their name their word.

### Tools

Over the canvas (F-MEAS-4; `@molstar/ui`'s `ToolChip` in the stage's overlays, stage §3.3): while a tool is on
(`models.tool`, plugin › Tools › Tool mode), the active tool's chip, the same for measure, clip and move: its name, what
to click ("Click two atoms for a distance"), what it has so far (the tool's `status`: "1 of 2 picked" while measuring),
Esc, and Done (`tool.clear`); a tool with modes shows them as a strip first (the measure tool's kinds: Distance, Angle,
Dihedral, Label), another chosen being `tool.set` at it. The toolbar's Measure has a menu of the kinds (the tool on at
one). The pill's Measure, and M (`measurement.tool`, a key of the keymap), turn the measure tool on at its last kind,
pressed while on; a press on the button ends it. The canvas's clicks are the tool's (the plugin's: the bindings yield).
**Escape** ends a tool wherever the focus is in the viewer: a rung of the ladder after the inner layers (a menu, a card,
the shell's Expand: each prevents the key it took), before the keymap and its focus and selection rung (EC-345; Command
menu › Escape's one order).

### Menus

A menu is about what is under the pointer, there and then (`views/selection/stage-menus.ts`, no DOM: `StageMenuRows`
over a `StageMenuHost`, a plugin and a `run`; a viewer gives its overrides, its places' rows, its legends:
`viewerMenuHost`). A band alone has them (`mountSequenceBand`), a canvas alone once the page asks:
`mountCanvasMenus(plugin, element)` (`@molstar/struct-viewer/ui`), its code a chunk of its own, so `createStructCanvas`
pays nothing for it. On a page that has no UI root (either alone) they open in a UI root of their own, the styles
adopted where the canvas is, light or dark by the color behind it (with none they drew as the browser's buttons). **A
row names what it runs** (`MenuRow`: its `command`, or the commands before it; one that names neither does not compile),
and is there only where that is composed; one that leads to a view only where the page has the view (`leadsTo`). The
bar's rows and its words' press too.

- **By kind**, routes on ui's `ContextMenus` (context-menu §3), nine rows at most, the rest under More…, one menu open
  at a time:

| On                                 | Rows, in groups                                                                                                                                                                                                 |
| ---------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| atoms (a bond: its two)            | Focus (Clear focus on what is focused), Show surroundings, Color…, Show as…, Hide · Select, Add to selection (while something is) · Measure from here · `atom-menu` · Make a component, Copy address · the mode |
| a volume, a shape, a particle list | its Scene row's actions (scene.md, Tree, Actions), Hide, and Select, Add to selection or Remove from selection of the part pointed at (`RowsOn.part`)                                                           |
| what is selected                   | Focus, Color…, Show as…, Hide · Remove this from the selection, Clear selection, the mode · Make a component…, Measure…, Clip…, `summary-menu`, More in Selection                                               |
| nothing (the canvas)               | Clear focus · Focus the selection, Clear selection, the mode, Select all · Reset camera, Previous view · Hide or Show legends · Export image… · `canvas-menu`                                                   |
| a residue of the sequence band     | the atoms' (no measurement: no atom is pointed at), with Show the whole sequence while zoomed, `sequence-menu`                                                                                                  |
| the band off its letters           | Show the whole sequence, the Sequence row's actions, `sequence-menu`                                                                                                                                            |

- **One order**: the thing, the selection, the mode, the view, what leaves; a divider between groups. Why: a hand learns
  a place, not a list.
- **Not there, or greyed**: what cannot apply to the kind or to the state is not there (Clear selection and Add to
  selection with none); what is there but cannot be done now is greyed with why (Copy address where no address names
  exactly the atoms).
- **Copy address** writes what reads back to the same atoms (`targets.addressOf`: plugin › Commands › Targets), never an
  empty text: what is on the clipboard stays.
- **The title** is the thing's short name (`targets.nameOf`: "HOH 333 · Chain A", both numbers where they differ, the
  copy after its chain), not the hover's lines; a volume's, a shape's or a list's its node's label.
- **What a menu is about stays lit while it is open** (`menuAbout`: the highlight channel `menu`, over the hover's, run
  as the plugin's own), in the picture and the band; the selection's menu lights what was pointed at. Why: the pointer
  goes to the rows.
- **It goes: the menu closes** (`asItGoes`; a Scene row's too), whoever removed or replaced it (an app, an undo, a load,
  a new assembly); the selection's as it is cleared. Nothing else is said. Why: every row was about nothing.
- **A press that closes a menu does nothing else**, on the canvas and on the band (ui popover §4): no focus ends, no
  selection is cleared, the camera stays. A drag still turns.
- **One list a kind**: the actions are the pieces (`core.atom.*`, `core.selection.*`, `core.canvas.*`) and the rows'
  table (`SceneRowActions`), so an override or an added row changes every menu that has it.
- **A menu's Select never changes the mode**: a row must not change what clicks mean. The mode is its own row (Select
  mode in Interact, Interact mode in Select), with its key.
- **In the selection**: a thing whose atom under the pointer is selected opens the selection's menu (`inSelection`,
  `holdsSelection`), so a row acts on the set, titled in the bar's words. The picked atom, never the whole pick: a
  residue sharing one selected atom keeps its own menu. Its title's narrow ("Narrow to GLU 12", Alt+↓) opens the thing's
  own at the same point, the widen (Alt+↑) comes back.
- **A check that fails says so**: false for a real "not in it" (`struct.target.no-structure`, `struct.scene.not-found`);
  any other false too, a warning `struct.viewer.selection-check-failed`. A row whose selection was cleared while the
  menu was open runs nothing and says so (`struct.selection.empty`).
- **The bar's ⋯ is its own** (uncut): Focus, then what the selection's menu has from Make a component… on.

**The ways to one** (`menuGestures`, `views/selection/canvas-menu.ts`; the canvas and the band alike): a right click
within the click slop (a right drag is a pan; the browser's menu suppressed either way; one pressed or released
elsewhere forgotten), a press held on touch (the lens's in the band while the lens is on: the Sequence row's "…" has the
rows then, and a residue tapped is selected: the bar's ⋯ is its menu), and the menu key or Shift+F10 on the canvas or
the band: the selection's menu, else the focused thing's, else its own. A press held for the canvas's menu is no click
when it is let go (`takeClick`, once: a headset's click has no press before it). **The last press wins**: the canvas's
answer comes later, and a press, Escape, the wheel or a drag drops one that waits. Why the key is heard: macOS sends no
`contextmenu` for it. The first row takes the focus on every path. The canvas asks `scene.pick`, whose answer comes
later, so it opens the menu itself (`openRouteMenu`), not through `installMenuRoutes`; Add representation's list is
loaded before the menu opens.

## Looks

`views/looks/`: the look's pieces over the plugin's `look-menu` (plugin › Presets › Menu). Models with no DOM
(`looks-model.ts`, `canvas-card-model.ts`), tested in Node; the views draw them.

- **Preset and Styles**: the command menu at the `preset` and `styles` groups (Scene's toolbar, Command menu). Preset's
  rows are the plugin's (`structure.apply-preset.<id>`): the presets' groups as captions, each row's painted thumbnail
  and description in ui's row, the mode as the group's toggle in the menu's head; a row runs on pick, nothing previewed
  on its rest (`config.presets.preview` off by default: the menu a plain command bar). With the flag on, a pure row's
  rest previews it on the canvas, and the stage's corner says "Preview: <title>" while it shows; while it is drawn the
  menu steps aside (dimmed to 0.3, `CommandMenuModel.previewing`, `ViewerCss`) so the structure under it shows. Preset
  opens on the presets, Styles on the quick styles' rows (Default, Illustrative, Stylized), then Color by, Color, the
  palette, a style layer, Wiggle (v5's Dynamics, Uncertainty, Clear). Save look as preset is `preset.save-current`'s
  sentence. A style layer (`representation.add-layer`) lists the layers the current structures already have under its
  sentence, as the layer list (`views/looks/layer-list.ts`, `StructLayerList`: the Selection panel's model too; edited
  in place, dragged, removed, cleared through the four layer commands).
- **The theme picker** (Color by's own form): `ThemeTilesModel` lists every theme of the engine (`look.load-themes`
  first: v5's list) that applies to the first current structure, a ui `Swatches` row per category, "Applies to some (n)"
  last; each tile painted with what it applies (Swatches, below; a placeholder until painted, or for a theme with
  neither data nor a table), one preview at a time; the picked theme's help under the tiles. Element symbol is a tile
  per carbon color (v5's `carbonColor`: by chain, its default; by entity, uniform, by element), each painted with its
  params and run as `params` (the picked tile read back from them, `tileKey`). The theme's own params stay in the
  Options fold (v5's every param).
- **Swatches** (`swatch.ts`, `themeSwatch`: the Color by tiles and the inspector's): a theme's swatch paints what it
  applies to what is drawn, from the legends' source (`ThemeInfo.legend` with `drawn`: the node's data, cut to it): a
  table's entries as bands (ui's `SwatchOption.bands`), at most 16 (Element symbol: the drawn elements, a single Zn too;
  a node that draws a ligand, the ligand's), a gradient's ramp a gradient; element symbol's carbon band is its carbon
  theme's own swatch (by chain: the drawn chains'), as the theme colors carbons by it. Only a theme with no legend
  paints from its strip (`themes.preview`: a strided sample misses a rare element). Legends cached per plugin by the
  structure's and the drawn nodes' versions, the theme, its params and the palette (256, least recent dropped). Why
  bands: a gradient between categories reads as a scale (C, N, O, S read as a rainbow).
- **Theme help** (`theme-help.tsx`, v5's color theme help): wherever a theme is chosen, the chosen theme's description,
  then its legend over what is drawn (the plugin's one source, `ThemeInfo.legend`, plugin › Themes › Legends), then
  "Show on canvas" or "Hide on canvas". In Color by's form, under the tiles: ui's Legend over the structure, folding to
  its title (the fold `legendFold`, one per theme and plugin, shared with the corner), the toggle `view.legends`. In a
  representation's full form, under its Color theme row (ui's param help, its ?; `representationThemeHelp`): the legend
  over what that representation draws (read again after each change of the engine's data: a component edited, a
  structure replaced), the toggle that representation's legend (`representation.set-legend`; shown again while every
  legend is hidden, `view.legends` shows the corner too), as Scene's row menu's Show legend. Uniform has a description
  and no legend. The quick section has none. The Selection panel's color takes a color, not a theme: no help there.
- **The palette** (`representation.set-palette`'s own form): Default, Standard (each theme's own: painted as the chain
  theme's list), Colorblind safe, painted from their colors, and Custom: colors typed as text (`#rrggbb`, `rgb()`, a CSS
  name, by commas or spaces), set as a list.
- **Legends** (`stage-looks.tsx`, in the stage's `topRight` column): the legends of the themes the visible
  representations are colored by (`lookMenu.legends`; uniform none), in the stage's top-right column, under the hover
  label's `top-right` place (stacked, never overlapping; a floating stage pane opens in another corner while they show,
  the shell's `freeCorner`), on the raised surface (the same in both UI themes), at most `viewerSpec.legends.max` (3),
  each table at most 12 items then "… n more", a gradient a ramp, one with no entries never drawn;
  `viewerSpec.legends.show` is the default, **false** (legends off until asked for: the author, 2026-11-27), and the
  person's `view.legends` (the command menu's View group, the canvas menu's Hide legends) is kept over it in the
  settings' `layout.legends`; the views given no spec (the Scene menu's Show legend) read the viewer's default through
  `setLegendsDefault` (per plugin, undone with the viewer). Show legend (Scene's "…", Show on canvas) shows that
  representation's legend **alone** (`lookMenu.ownLegends`), the others staying off, and off again leaves none behind;
  it changes no kept choice, and its row is checked only while that legend is on the canvas. Why alone: a press on
  Cartoon that brought Ball & Stick's elements too, which then stayed, was no answer to it. Hide legends (the canvas
  menu's, while any shows) takes those as well; Show legends shows all. A legend folds to its title (the ui Legend's
  own: its title a button, a chevron after it, right folded and down open: a folded legend never reads as an empty
  card), the fold kept per theme for the plugin's life (`legendFold`, shared with the theme help; never saved), so a
  theme applied again stays folded. The list is compared by value: the engine's data changing without the colors draws
  nothing again. Only a legend's title there takes the pointer. A representation whose legend is hidden
  (`representation.set-legend`: Scene's Show legend, its full form's Hide on canvas) adds nothing to the corner.

### Canvas settings

Settings' first part (`CanvasSections`, viewer › Settings; the toolbar's Canvas settings opens Settings at it): one
search with the rest of Settings (ui's `formSearch`, styles §8.4: a section with no match hides, one that matches
opens), `CanvasCardModel`'s look sections as expandable wells (a form of one row draws no heading), in the design's
order: Background, Lighting and effects (lighting, occlusion, shadow, outline, fog, illumination, depth of field, bloom,
glow light, tone mapping, effect order), Marking, Camera, Clipping, then extensions' `canvas-section` parts. The model's
This device section (the canvas's design: Performance, Graphics backend, XR, Camera and controls) is not drawn: the
device's rows are the preferences' groups (the same settings). Marking has one row of the look's own beside the
engine's: Adapt the selection color (`marking.adaptive`, off by default: plugin › Selection › Marks). Each look section
is the one form over the engine's params (`canvasLookParams`, plugin › Canvas › Look and device): each row's edit is a
transaction on its section of the look (`models.canvas.edit(view, section)`, `canvas.set` with the section as the row
makes it: every reader of the look has it at once, a drag one step), a background row's on its item alone; a device
row's on its setting (`setting:device/<key>`, `settings.set`, no step; Settings' rows of the same setting are the same
key). The forms load in place when the look and the device change (an undo, another view); a row held by its press keeps
what is being edited. The background's color is the one the canvas shows (the shown background over the look's: the UI
theme's), followed; Transparent or a style never sets it, so the background goes on following the theme. Why: "0, 0, 0"
beside a white canvas is false. The background's style carries the offered background styles (plugin › Canvas ›
Background styles) as its Presets: a flat group around the style (v5's Presets menu over it), none offered no group;
followed (`sectionList`: a style offered or taken while the card is open makes the Background section again). Every v5
canvas setting is a row (a test reads v5's `SimpleSettingsParams` from its source): its look items are the engine's own
params (Clipping's Near beside Far, the engine's `cameraClipping.near`), their labels in sentence case where the
engine's are not (Glow light, Tone mapping, Field of view: Struct\*'s labels over graphics' params, graphics untouched),
the device's v5's groups; the trackball's spin is the device's (and the toolbar's Spin), the layout the shell's.

**What the canvas draws** (`views/looks/canvas-drawn.ts`, over `models.canvas.drawn`, plugin › Canvas › Look and device;
the classic UI's rule, its `limitCanvasSettings`): a row of what the canvas does not compose is hidden (an effect
section it does not list; illumination, multi-sampling and the volumes' resolution where its context lacks the pass,
illumination's budget and pace with it; sharpening and antialiasing where it does not list them), a row the device
cannot draw is disabled with the device's reason (`ParamsFormModel.disable`: an effect's row, illumination's switch row,
the device's rows). A row whose part is a lazy loader (plugin › Canvas › Parts) stays usable and says under it what its
code does (`ParamsFormModel.note`): "Loading…" while it comes, "Could not be loaded" and how to try again where it
failed. Illumination is one row like Fog: the engine's group switched by its `enabled` (ui's `switchedBy`, params §2),
its switch and its sliders, its rows behind the switch (all of them, the engine marking none essential: no Advanced) and
not drawn while it is off, so none of them gives a reason; its device rows, Budget and Pace, are disabled with "Turn on
Illumination to change this." while it is off, in the card and in Settings (`disableDevice`; the device's reason first
where it cannot draw the pass), the display range's row's help ends with what is in effect ("HDR: not available (this
screen is not HDR)": `SettingsViewModel.help`, the form's host help, followed in place). The effects' order (Effect
order, after tone mapping) is one row (`EffectOrderModel`, `effect-order.ts`; drawn by `effect-order-view.tsx`): its
control a disclosure saying how many effects (`aria-expanded`, `aria-controls`), opening under the row the list of the
output chain's effects the canvas lists, first to run at the top (the look's `effectOrder` over the engine's own
priorities, ties by id as the engine breaks them), each named as its section reads (Depth of field, Tone mapping,
Antialiasing, Sharpening: `effectName`, `EffectNames`, the card's effect sections titled by the same; an effect not
there, its id as a sentence-case label). The list is ui's reorder (Visual language › Reordering): a row dragged by its
grip, the grip's ArrowUp and ArrowDown a place at a time, the focus on the moved row's grip (rows by place, so the moved
effect's row is the one at its new place); a move writes the whole order, each effect the number of the place it lands
in (`movedOrder`: the order's own numbers, ties spread ten apart first), one `canvas.set`, one undo step; a move shows
at once and the next builds on it (the order as moved while its runs are on their way: two quick keys lose neither),
standing only on the look and the canvas it was made from: an undo (at once, even back to an order of the moves in
flight), another edit or another canvas drops it, so a later move never sends an undone one again; the list follows the
look (an undo). Closed by its control, the focus stays on it. Why one row and a list: the order is one thing, and
numbers per effect said nothing a person could read. With no canvas every row shows and the order has none. The card's
sections and Settings' device groups are made again where the rows change (a canvas attached, another: the effects,
passes and order listed, never the display range, so a screen change replaces no form, keeps the focus and a held row),
the reasons set again otherwise (another backend); a form replaced holds no subscription of its own (`ParamsFormModel`
has nothing to dispose). Why: a setting the canvas cannot draw would change nothing the person sees; a pass the host did
not compose is not this viewer's to offer. Tested per row on the testing canvas (`canvas-drawn.test.ts`).

## Snapshots

`views/snapshots/`: the Snapshots tab (`core.tab.snapshots`, `fill`), a chunk (`snapshots-tab.ts`); its model is
DOM-free (`snapshots-model.ts`, tested in Node). Every action is a `snapshot.*` command as the person's; the list's
edits are saved, never undone (plugin › Session › Snapshots).

- **Split as Scene** (the author, 2026-11-30; ui's `ViewSplit`): the rows above, the picked step's editor below ("Pick a
  snapshot to edit it here." with none), the lower part's share kept (`keptSplit`, `splits.snapshots`).
- **Toolbar**: Add (a ghost button at the start: the current scene as "Snapshot n", n the next number from the count
  that no step's name uses, nor the removed one's while it can be restored (neither a remove nor a Restore makes one
  repeat), then applied and picked, so its editor shows), what Add includes beside it (a popover of the session's
  levels, at least one; `config.snapshot.include` until the person picks), Play (from two steps; none with none:
  EC-180), the Story (docked: Story), the list's view (an icon-only `Segmented`, compact or expanded). The view and what
  Add includes are kept per viewer in the `layout` store (`snapshots.view`, `snapshots.include`), never in a session or
  a snapshot. Clear all is the command menu's only (`snapshot.clear`). More (⋯) opens its menu under the button (ui's
  `openMenu`, its `aria-expanded`).
- **Rows** (`role="option"`, numbered, `#key` · the description's first line as text): compact, one line, its icon slot
  kept empty (the titles on the text column under the toolbar's labels) and the shared grip (`ReorderGrip`: drag, or its
  arrows) among the trailing actions before Retake, as every reorderable list's (the author: "maybe we should show the
  grip on the right too like in other places of the app?"); expanded, ui's `ViewRow` `lg` with the step's picture
  (`snapshots.image(key)`), a tile with the step's number where it has none (ui's `data-media-placeholder`: the names on
  one column, never an empty one). A click or Enter picks the row and shows it (`snapshot.apply`), the row's node and
  focus kept (a row unchanged is the same value); a press moving under 4px is a click, not a drag (ui's `reorderRows`);
  on the picked row it unpicks (the scene stays), as Scene's rows; the picked step renamed (here or elsewhere), the pick
  follows it; gone, nothing is picked; A step's picture is the view a moment after Add and Retake (`export.image`, 256
  px on its long side, then `snapshot.set-image`; none without a view): the tile stands until it arrives. The picture is
  asked for by the step's id and taken once the camera has eased into it; the step gone or retaken meanwhile, or the
  camera no longer its own, drops it. Retake and "…" on hover ("…": Retake, Move up, Move down greyed at the ends with
  why, Remove); drag (`reorderRows`, the whole row the handle) or Alt+↑/↓ moves (`snapshot.move`), the focus kept on the
  row; ↑/↓, Home and End move the focus through the rows; a right-click (Shift+F10) opens the row's "…" menu. The view
  switches in place: no row is made again.
- **Remove** is no undo step and asks nothing: "Removed "…" · Restore" under the toolbar for `viewerSpec.restoreMs`
  (`snapshot.restore-removed`; the plugin decides "too late" by `config.snapshot.restoreMs`), then its ✕ ("Dismiss",
  reached by Tab: `dismissRestore`, the row and its time gone; the focus in it goes to the list's Tab stop, else the
  list); a press elsewhere on the row does nothing. Why: a notice with an action has one (ui status §1), and Restore
  stays safe from a stray click. The focus (`removeRow`): a row's Remove with it in the row (itself or its ⋯, where the
  menu gives it back) or lost on the page goes to the row now at the removed one's place, else the previous row, else
  the list, with no row left the notice's Restore; Restore from the notice gives it to the restored row; elsewhere (a
  field, Add, the canvas) it stays, and a failed remove moves nothing. Why: the row and its menu go with the focus,
  which a keyboard user would find on the page (`body`); a focus the person put elsewhere is theirs.
- **Empty** (EC-180): "No snapshots. Add the current scene as one." with no Add of its own (the toolbar's is the one:
  two would be one control twice, and a press on a body's Add would take the focused control away as the row appears);
  no playback chrome.
- **Session** (the toolbar's More, v5's Save as File and Remote States): Save session (`session.save`, `archive`: with
  its data, v5's Session) and Save state (`tree`, v5's State) to the page's download, Open session… (`.molx`, `.molj`,
  `.molsx`, `.molsj`: `session.open { file }`), each with its story. While one runs, More is at work and says what runs;
  Add, a row's Retake and its Apply are at work on their own button or row. No press is taken twice, and the model
  refuses a second save or open while one runs. No Share: the viewer has no state server (the author, 2026-12-01: not
  supported in this viewer for now; a v5 fidelity exception, v5's Remote States' Upload): the plugin's `session.upload`
  stays, unused here (plugin › Session); a page opened with `?snapshot-url=` still opens it (the app).
- **Editor** (the picked step's, the split's lower part, its header the step and "n of N"): Name (`snapshot.rename`),
  Key (`snapshot.set-key`: the `#key` and `apply-snapshot=` links to it renamed in every description in the same edit),
  Show for in seconds (`snapshot.set-duration`; the list's delay is `null`), Camera in seconds where the step keeps a
  camera (v5's camera transition: how long the camera eases into it as the story plays or the step is shown; 0 jumps;
  `snapshot.set-camera-transition`), Description in Markdown (`snapshot.set-description`). No Preview: the step is shown
  by picking it, and the Story shows its description. The key is checked as it is typed (EC-181: empty, not a key,
  another step's), said at the field, never set; the form follows the step unless a refused key is being typed.
- **A setting is an edit** (plugin › Commands, Transactions: `editorEdit`, `transitionEdit`, `includeEdit`): the form
  shows the value from the press and goes back when it is refused. The camera's seconds and its easing are an edit each.
- **Transition** (v5's frames, under the editor's form): its summary ("n frames · s", or "None: add a frame from the
  scene"); with frames, Autoplay and Loop and each frame's length in seconds (`snapshot.edit-transition`, one run a
  change); Add a frame (`snapshot.add-frame`: the scene as it is now, 1 s; the first makes the transition), Remove the
  last frame, Remove the transition (`snapshot.set-transition { transition: null }`). Why frames from the scene: a frame
  is a state of the data, which only the scene can give.

## Story

`views/story/`: the Story panel (`core.card.story`, a `fill` on-demand panel docked in the panel, Layout), a chunk
(`story-card-view.tsx` loads `story-card.tsx`). Opened by `view.open`, the Snapshots toolbar, and on its own after a
load that brought a story (EC-58, `openStoryOnLoad`: the step list at the load's `loaded` differs from the list when the
first load in flight started, so an edit or an undo before it never counts, and two steps or one with a description).

- **It tells the step asked for at once** (`snapshots.asked`: header, text, the bar's place), its scene when it is read.
- **Its header is the current step's title** (the part's `heading`: one title, never "Story" over it); "Story" with no
  step, or when the description's first heading repeats the title (`headingRepeatsTitle`): the heading stays.
- **The body** is ui's `StepCard` (`bare`, `title: false`) over a stepper on `plugin.models.snapshots` (every move a
  command): its step row the playback bar (`StoryPlaybackBar`, `inline`) while `viewerSpec.playback.place` puts it in
  the card (`auto`, `card`; then the stage's corner has none), none for `stage` and `off`; the description with the
  Markdown host, images at most `viewerSpec.markdown.maxImageHeight` (320); its footer the narration's bar
  (`plugin.models.audio`: play or pause, the time, stop, close) while a link opened audio. Hiding the panel (its ✕)
  closes the narration (`audio.close`, `closeNarrationWhenHidden`: its body is kept while hidden).
- **Empty** (EC-180): "There is no story. Add snapshots to tell one." with a way to the Snapshots tab. A step with no
  description says "This snapshot has no description. Write one in Snapshots." with the same way.

## Markdown

`markdown.ts` (`@molstar/struct-viewer/markdown`, a subpath: only lazy views use it, so the start carries none):
`createMarkdownHost(plugin, { inert?, images? })`, the host every description is shown with (the Story card, the
editor's preview; a custom UI's). Each link read by the plugin's `readLink` against its commands and
`config.security.linkCommands` (plugin › Markdown):

- **A command link** runs its events' commands in order as `link` (`enter`, `leave`, `click`; a failure stops the rest);
  one with no click is `hoverOnly` (a tap shows its highlight: ui markdown §2). Focus and blur are enter and leave
  (ui's).
- **`#key`** applies its step (`snapshot.apply`, as `link`); one to no step is inert: muted, "No snapshot "key"".
- **Blocked and unknown links** are muted text with the reason (not safe for links; not a link this viewer runs).
  **`https:`** is the renderer's own (a new tab).
- **`inert`** (a preview): command and step links drawn, nothing run.
- **Pictures**: an archive's own from its bytes; one on the web a link (the renderer's), or with `images: 'policy'`
  shown if the read policy gives it as a file's (plugin › Session › Snapshots), else a link with why. Why two: a file
  opened in a viewer was not chosen as a page to read, a story was; the picture's server sees the reader's address.
- **Pictures together** (`markdown-pictures.ts`): each read as it comes near the view, once a text, four at a time (one
  over 3 s holds up no other), within `config.markdown.images` for a text (100, 128 MB, 200,000,000 pixels) and for all
  texts shown (300, 256 MB, 400,000,000); one past it is a link with why. A text's go with its scope (the step's), not
  the page's. A drawing's address is a `data:` one, which has no origin: opened in a tab, its script is not the page's.
- **Inline renderers** (an image whose `src` is a link): `color-swatch` (a tile of the text's size, a hairline edge),
  `color-palette-colors` (a bar, `-discrete` in steps); a color is a hex or a name, never an expression. Another engine
  renderer is its alt text (EC-365). A link whose refs (`focus-refs`, `highlight-refs`: `snapshots.placesOf`) resolve to
  nothing is inert and muted, "Nothing named `lig` in this scene" on hover (EC-362); one with some resolving acts on
  those. While a step asked for is on its way (`snapshots.asked`) a link is live and runs nothing that is not there; it
  is judged by the step's own scene. Why: the text is told first, and the scene of the step before lacks its nodes.

## Export

`views/export/`: the Export tab (`core.tab.export`, the rail's Export after Snapshots, the panels' width), opened by
`view.export { section?, output? }` (mod+E; the toolbar's export button, the canvas menu's Export image…,
`export.image`'s place in the menu). Why a tab, not a card of its own width: one place for every export, and a crop at
the panel's width is enough. The panel is a chunk (`export-view.ts`); its models are DOM-free (`export-model.ts`),
tested in Node.

- **Sections** (expandable wells, open as the person left them this session): Image (open first), Camera, Session &
  state, Geometry, Models; extensions' `export-section` parts after (the app's: Web page,
  `@molstar/app-builder-extension`'s `export.app`).
- **At work**: each file is an action of its own section (`Pending`), its button at work from the press until the file
  is handed over; the other sections stay free.
- **Outputs** (`export-output` parts, an extension's animation): with none the section is Image, its body the image's;
  with one or more it is "Image & animation" (`outputsTitle`: the parts' labels after Image) with an Image | … switch
  over the body (a strip while the names fit, else an Output select: ui's styles §5, `segmentedFits`)
  (`ExportImageModel.mode`: `image` or the part's id); a picked part that goes takes the switch back to the image
  (`offerOutputs`), and the plugin's request follows the switch (`output`). `view.export { output }` opens the tab with
  that output picked (its subject; the command menu's "Export a video…"). Why a slot, not a command check: the output
  brings its own options and footer (Image & animation).
- **Added sections** (`export-section`) come after the view's own; of a negative `order`, before them.
- **What it starts at** is the spec's (`export.image`, `ExportImageStart`: `size` in `export.image`'s words, `autoCrop`,
  `format`, `transparent`, `name`): a page that asks for one size sets it, the person changes it from there.
- **The shared frame**: the preview with its crop, Resolution (and its Custom and Print rows), Expand, Axes, Scale and
  Legend are drawn for every output and kept when the switch flips (`frameForm`, `FrameKeys`). The rows are drawn by the
  output in its own `FormGroup`, first: the image's with its own rows (Format and its quality, Transparent, Name, the
  path tracer's: `imageForm`) and footer; a part's with its form, given as `ExportOutputContext.exportFrame`. Why: the
  labelled rows of a section share one value column (Visual language › Layout, L2), and only forms in one group do. Both
  forms are views of the one `form` (an edit is its). An output reads the frame from the plugin's request
  (`models.export.request`: size, crop, overlays). Why: an animation is framed as the image is; flipping the switch
  never loses the framing.
- **Image** (`ExportImageModel`): the request, its plan and the preview's state are the plugin's `models.export` (its
  `edit` on each change, with the whole request: `edit` merges, so what the view leaves out is cleared; its `plan`
  re-resolved with the look and the view's size, its `preview`); the preview (the same `export.image` path run quiet: no
  status message, no task, no busy overlay; raw RGBA at 320 px on its long side, with the request's overlays as the
  download draws them (Axes, Scale, Legend: a toggle shows in it; without them each toggle rendered the same picture
  again, the flicker measured: one render and one canvas commit a toggle, nothing drawn new), again 300 ms after the
  request, the look, the camera or the plan changed, only while Export › Image is shown: `watch`, its subscriptions to
  the look, the camera and the plan made then and dropped when the tab is hidden (the view's scope inactive, `onActive`)
  or the section folds; shown again, one render, at once (not after the 300 ms: the section opening resizes the stage,
  and each step of it restarted the wait, so the first picture came seconds late; what changes meanwhile renders once
  after it); paused too while a task holds the app (a video on the shared pass: `stale`, again when it ends); hidden, no
  render, run or message: why, a hidden preview would render on every scene change): a change marks a settled preview
  `stale`, a render that saw one ends `stale` and renders once more after it (a pending flag: a change mid-render is
  shown) (EC-195); the crop (ui's `Crop`, crop §1, over the preview: its pixels the frame's, its smallest side
  `config.export.crop.minPx`, a tab stop only once the preview has a picture); any change of it makes a manual box,
  Auto-crop off: one state for the crop; a drag or a held key given up (Escape) gives back what was there, Auto-crop on
  again if it was (`cropGesture`); v5's Crop fits the settled preview's content box with a tenth around it once, then it
  is a box like a drawn one); Auto-crop is `crop: 'auto'` (the content box with `config.export.crop.autoMargin` around
  it, inside the frame: the box shown on the preview is the render's), on for a new export (why: an image without the
  empty frame around it); **Expand (px)** (0) adds frame pixels on each side of Auto-crop's box or a drawn one, inside
  the frame (the request's `crop.expand`; no crop, none): the dashed box stays the one the person moves, the footer's
  size has the Expand; the row shown only with a crop (Auto-crop on or a box: the form's hidden `hasCrop`). Where the
  region encoded is not that box (an Expand; another output's region, `models.export.region`: an animation's drawn crop
  made even or its fitted Auto-crop), the preview outlines it too, dotted and muted, not a target (`encoded`,
  `data-export-encoded`). Why: the box moved and the picture encoded are both seen, the handles stay on the one moved.
  The controls are v5's model (`CropControls`, the screenshot helper; the author: the earlier three buttons' logic
  "doesn't make sense"): **Auto-crop** a switch, "Auto-crop On" / "Auto-crop Off" (pressed while on): on, every render
  crops to its content and the box follows; turned off, the whole frame (v5 resets the crop as it turns off); off,
  **Crop** fits the content once (the content: pixels not the background drawn, the shown one over the look's, as v5
  crops against the canvas's) and **Reset crop** (shown only while a box is not the whole frame, `cropped`) restores the
  whole frame, Auto-crop staying off; a box that is the whole frame is none. Each change is one write of the request
  (one step), so the switch, the buttons, the box shown and the image exported always agree; the controls a row under
  the preview's well (v5's place: never over the picture or the box's handles), the switch at its start, Crop and Reset
  crop at its end; the picture centred in its well, the frame's aspect, at most 80 units high; Auto-crop's box shown
  only once the preview settled (the content box of its picture, EC-195), and an export with it waits for the settle up
  to `viewerSpec.export.frame.maxWaitMs` (2,000), then the render crops itself; the options as one form
  (`imageParams(formats)`: Resolution with its Custom (v5's minimum, 128 px) and Print rows by `hideIf`, the size held
  as typed (picture §1), converted exactly and shown rounded, so a unit's change keeps the pixels; first a figure two
  columns wide, 180 × 120 mm at 300 DPI, `FigureSize`; Format (JPEG HDR, a JPEG with its gain map, everywhere; WebP only
  where the page encodes it: `imageFormats`) and quality, v5's 0.9, JPEG HDR's headroom (v5's 4); Transparent not for
  JPEG nor JPEG HDR; Axes, Scale, Legend as `overlays`; Name, the file's; v5's path tracer rows, Extra iterations and
  Iteration time, sent as `illumination` with the look's illumination on); the footer (ui's `ActionFooter`: the output
  line as its info, Copy as its second action, Export image greyed with `export.image`'s refusal or its dry run's). Copy
  makes the clipboard's item at once, in the gesture, its PNG a promise (Safari takes a write only there); without a
  clipboard for images, or the write refused, the PNG is shown to copy by hand (v5's, EC-192) until Done. What an action
  did goes to the status line.
- **Camera**: `cameraFacts` (v5's rows, the MolViewSpec camera) and Copy MVS camera; a value is cut (ui styles §10) with
  its whole text a tooltip (`data-tip-overflow`). No Save or Load viewport: the camera's facts and its MolViewSpec copy
  are what the section is for; `camera.snapshot` and `camera.set` stay the plugin's (a host's camera file).
- **Session & state**: one form (`SessionParams`): Name (a labelled row like the rest, its placeholder "From the loaded
  entries"), Include (`session.save`'s levels, v5's canvas3d and interactivity the scene's) and Thumbnail (v5's image:
  the view through `export.image`, 256 px, as a data URL) and Play on load (v5's: the story plays when the file is
  opened, `session.save { playOnLoad }`); a line pointing to Snapshots to prepare the session (a snapshot with the
  default settings is made otherwise); no Duration (a step's display time is a snapshot's: v5's durationInMs is reached
  there) and no shortcut shown (the save has none here). Save session (`form: 'archive'`) and Save state (`'tree'`). No
  Upload: no state server in this viewer (Snapshots, Session). **Geometry**: with `export.geometry` composed (the
  geo-export extension's `./struct` entry; the app composes it), the format (a Format select in a form,
  `GeometryParams`, as Models': glTF, STL, OBJ, USDZ) and Export, greyed with the command's reason; else it says it is
  the extension's. **Models**: `export.models`, one form (`ModelsParams`): a Format select (mmCIF, BinaryCIF) and a
  Selection switch (on: the selection only; off: every structure), Export at the foot. Why not strips: a labelled field
  reads as what it sets, and the form is the other sections' pattern.
- **Reasons, live**: each footer greys with its command's refusal (`commands.describe`), asked again whenever what the
  `when`s read changes (the commands' context, the scene's roots, the views, the runs): a load or a clear greys or frees
  Models without reopening; the image's dry run is asked again when a view attaches or goes.
- **Ports** (`ExportPorts`): `save(file)` (the page's download), `copyImage(png: Promise<Blob>)`, `copyText` (the
  clipboard where it takes them); a test passes its own.
