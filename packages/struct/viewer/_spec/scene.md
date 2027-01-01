# Struct\* viewer: scene, volumes, sequence

Part of the specification indexed in [README.md](README.md).

## Scene

`views/scene/` (the `core.tab.scene` part, `fill`): the toolbar, the tree, the inspector of the picked row.
`SceneTreeModel` and `SceneInspectorModel` hold everything, with no DOM (tested in Node); the view draws them. Every
action is a command run as the person's (`viewer.run`); a view writes no model.

### Tree

- **The rows** (F-SCENE-1): each structure (its facts: "1,213 atoms · 2 chains" from `scene.facts`, nothing while
  pending) with, in order, the frame row (while it has frames: Trajectory), Entities (lazy: `children(id, 'entities')`
  read only when opened, a Loading row until its group is ready, EC-36; entity rows with their leaves: a polymer's or
  water's chains, a ligand's or a glycan's residues, one per instance, label and author ids both where they differ,
  `HEM 508 | A [B in the file]`, plugin › Scene › Entities), Sequence (with the sequence feature, while the structure
  has a polymer: Sequence), Components (each component and its representations), Extras (when not empty); then the
  sections Volumes, Particles (each list with its frame row, representations and cell: Particles), Shapes, Measurements,
  each when not empty. Open until closed by the person: a structure, Components, Extras, each component, a section, a
  volume, a particle list; the rest closed. The tree is at least five rows tall, then as tall as its rows (a `fit` view
  part that shrinks to scroll; ui's tree §1: a short tree keeps its place, a step of padding under its last row), the
  inspector right under it; with nothing loaded it says nothing (there is no row to pick).
- **A row a person's act makes is brought into view** once, not picked (`SceneTreeModel.made`: a measurement, the focus;
  one row by one run), unless the pointer or the focus is in the tree, whose rows stay put. Never a script's, a load's
  or a session's. Why: made below the fold, it looked as if nothing happened.
- **Long lists** (EC-35): a list past `showAllAfter` (8) shows its first eight and "Show all (N)" (a link row: Other
  rows, the one exception), which stays open (a search too); shown in full, a "Show fewer" row after it folds it back
  (the author: "now ability to collapse subtree once show more was clicked"). The tree is `@molstar/ui`'s virtual
  `Tree`: 2,000 chains shown in full are 2,000 rows, drawn by window.
- **Following the plugin**: the model reads only what is open (the lists, the lazy group's state, the facts it shows)
  and makes the rows again once per burst of changes (a microtask), keeping a row whose shape is the same, so its
  element stays; what a pass did not read is let go.
- **Labels** are `sceneDisplayLabels` per list (EC-32: "1CBS", "1CBS (2)"; "1GRM model 3"), never stored.
- **A row**: its kind icon, label, facts on the label's line (B6), a Loading mark once pending past the wait (the busy
  overlay's, `viewerSpec.busy.showAfterMs`, 1,000 ms; `delayed`: a hide, a show or a quick update never flash it), the
  row's marks (below), the eye (`scene.set-visibility`; the Components group's `<structure>/components`; an Entities
  row's `contents.set-visibility`; Density's and a channel's the stream's; **a toggle of one name**, "Visibility of
  <name>", pressed while shown (`aria-pressed` alone the state; ui's `data-eye` look), as a legend's eye (ui's legend
  §1), its name the row's label and, for a node under a node other than a structure, its parent's after it ("Ball &
  Stick, Ligand"), and the structure's display label while there are several ("Polymer, 1CBS (2)"): no two eyes share a
  name, `SceneTreeModel.eyeName`), "…" (a node with a menu). **Every eye edits a key** (`SceneTreeModel.eye`, a
  `Transactions.action`: ui commands §4.8): the row, its inspector's header and Space read one value, at what was asked
  in the press's own flush; the row `aria-busy` while it is on its way; pressed again it turns back; refused, it goes
  back and says why. Why: Density's eye starts a load that may take a while, and the row said nothing (the author:
  "every action the user takes should have "instant feedback""). A removed row dims with the press
  (`cell:<ref>/removed`), back when refused. The state tree's eyes edit the same keys. A saccharide's row (a branched
  entity's leaf) draws its SNFG symbol for its icon (`SnfgGlyph`, `views/scene/snfg.ts`, from the node's `saccharide`:
  the plugin maps the residue to its symbol), its name in the icon's tooltip (`β-D-mannopyranose (BMA)`). Why (the
  author): "the glycan community would appreciate that". **SNFG symbols** (`SnfgGlyph`): a saccharide's symbol from a
  shape and colors (a divided shape in two, SNFG's halves), outlined in `currentColor`, drawn through ui's `Icon` as a
  glyph of the viewer's (its fills its own colors, escaped), so sized as an icon (ui's styles §4.1); a tree row, a band
  and a hover label share it. Why the viewer's: its one caller; ui names no domain. A hidden node's row dims. **A
  structure's row begins with its number** (`#1 1CBS`, `numbered`) only while it is of use (plugin › Scene › Numbers:
  several structures, or ChimeraX's text in use); its menu has "Copy #1" always (`core.node.copy-number`). **A parent's
  eye** (the Components group, a component, a volume, a particle list; `scene-cascade.ts`) is ui's cascading eye (ui
  tree §2, `cascadeShown`): it reads shown only while it and everything under it is shown (hidden otherwise: the tree
  spec has no mixed state; a parent that draws with something under it hidden says "some hidden" after its facts on its
  line, `rowLine`), and a press shows all of them when any is hidden, else hides all, as one gesture of
  `scene.set-visibility` runs, asked at once, through the viewer's `run` (one undo step while the command is a commit,
  none with `scene.visibilityUndoable` off, as a leaf's; only the nodes that differ run); the status line says the row
  pressed, once ("Shown the components of '1CBS'", "Hidden 'Ligand'": `gesture-words.ts`, the words of the gesture the
  status bridge puts over each run's own), a leaf's press its own words, Undo as for a leaf; the row dims by its own eye
  only. A child shown alone under a hidden parent reads shown, its parent hidden. **An Entities row** says its atoms the
  same way (plugin › Scene › Hidden contents): some of them hidden, by an eye or by a text, its eye reads hidden, its
  line "some hidden", not dimmed, and one press shows them all. A particle list's press leaves its cell box as it is (a
  helper, not content); a volume's reaches its representations as a component's. The cascade follows every pass of the
  tree, a search's too, from the lists and nodes the pass watches (a change anywhere makes it again: about 1 ms a change
  at 150 components). A Components group with no component has no eye. Why: an eye that hid only its own row left its
  children drawn, and the parent read open beside its hidden child. The group's command keeps no memory of what it hid
  (plugin › Scene). A structure's and a leaf's eye are their own cell's. The pointer over a row runs
  `hover.set { target: '@<node>', surface: 'scene' }` (a representation: its component's), leaving it `hover.clear`: one
  pointer listener for the tree, the row found by the key its trailing part carries (no listener a row). Its kind icon
  follows the node (a representation's type). The actions show on hover for a fine pointer, always on a coarse one and
  on the picked row (`@molstar/ui`'s row, styles §8.5).
- **Loads** (`plugin.models.loads`, plugin › Loading › A load under way): each is a row at the end of the structures,
  where it will be: "1TQN · loading", "after 4V6X" while it waits, with Cancel, from the press on; "stopping…" once
  stopped, until it is taken back; failed: its reason, Retry and Dismiss. No eye, no menu, not picked. In a page with
  one panel too; a page with none has the picture's own waiting sign. The first load's row takes the place of "Nothing
  loaded". Why on a row: a load that fails after the person went on is said where they look for it.
  - **A thing with a ✕ stays where it is until it is gone** (`LoadsModel.shown`): the row is the place of what the load
    brings, which shows in it when it is over, in one frame, nothing before (a scene's, a session's too: while what was
    there goes, the rows stay as they are). A structure come while others load is one row, opened when none is on its
    way. One ✕ button for every phase, Retry before it: the focus stays on it (inert while stopping), and goes to what
    took the row's place. Why: the ✕ moved from under the pointer when building began, and the press hit what came. So
    its place takes no press for a moment after it (`restPlace`, ui dom §6).
  - **One that ended leaves its place while others load** (`LoadPlaces`): "1JJ2 · stopped", muted, nothing to press; one
    asked for again takes it, a structure that came takes one, and those left go with the last load. Why: a row less
    moved the others' ✕, in a tree scrolled to its end those above it too.
- **Marks act where they stand** and pick nothing: a uniform color (a volume's or a particle representation's, a density
  channel's) is ui's `ColorButton` over `Transactions.field` on the inspector's own key, so both show one value and a
  drag is one step; a representation's own look (`looks.overrides`) a palette that opens its reset
  (`representation.follow-look`); a warning (a failed target) leads to its list. What only informs (loading) has no
  button's look. A color by a theme has no mark. Not yet: a structure representation's color (a node carries none).
- **Picking** is the view's state (`SceneTreeModel.picked`, per Scene view): a click picks, and a click on the picked
  row keeps it (so a double-click never tears its inspector down); Escape, a click beside the rows and, for a coarse
  pointer, the inspector's own close unpick; a node that goes is unpicked (EC-37). Groups and sections are picked too,
  by their row's key; the Focus section picks its focused row. Space shows or hides a row with an eye; Enter picks only,
  as a click (the author, 2026-12-01: "pick only"); arrow keys move focus, never unpick; a right-click opens the row's
  "…" menu. Why not the plugin's: two panes pick apart, and a host's or an agent's run never replaces a person's pick. A
  double-click (or the row's Focus action; never Enter) runs `focus.set` on the row's target (`@<node>`; a
  representation: its component; an Entities row's focus named by its words, Focus); a row with none, its node's
  `opens`.
- **Actions** (`row-actions.ts`, the table `row-action-parts.ts`): one list of parts,
  `{ id, kinds, common?, applies, action }`, read by a row's "…", its right-click (Shift+F10), its inspector's "…" and
  bar, F2 and the header's pencil. Why one: lists kept apart drift, and an inspector with no form was empty (the author:
  "it should have the "common actions""). A part is for kinds of row: a node's kind, `group:<group>`,
  `section:<section>`, `density`, `place`, `focus`, `focus:recent`; each acts by ref (EC-33) and runs a command as the
  person's.
  - The canvas's menu on a volume, a shape or a particle list is this table's with no `tree` (Selection › Menus): `part`
    is what was pointed at (Hide, Select, Add to selection: a row has its eye), `adds` what Add representation offers.
  - `applies` is cheap (it also says, for every row, whether there is a "…") and followed where it is a state;
    `action`'s fields are live, as a bar stands; a submenu is built as it opens.
  - `common` is its place in the bar: at most four (`RowBarMax`), the table's before an extension's; never a dangerous
    one. `short` is its word there ("Add"): four keep their words in the panel's own width.
  - **Focus is always the row** (a representation's: its component); Focus the selection is its own action, offered
    while the row holds part of it. Clip this… and Slab through this… add the cut on what the row draws and open
    Selection's Clipping; Move… starts the move tool; Edit in Selection opens a measurement's options there. Include,
    Subtract and Intersect, and Make a component, are greyed with why while nothing is selected.
  - A group or a section has its one adding action (Make a component, Add track, Stream density, Load density…,
    Measure…).
  - An extension's `node-menu` rows follow the table's, on the kinds they name (frame.md, Menu rows).
- **Lazy rows** (an entity, a chain, a residue) are no scene model nodes: the tree reads them from their lists
  (`node(id)`).
- **Search** (F-SCENE-4) takes the toolbar's place: the matches by label in tree order, flat, over every node and the
  rows a lazy group computed; none: "Nothing matches 'xyz'." with Clear. Escape on an empty field or ✕ closes it.
- **Empty**: "Nothing loaded. Open Home or drop a file here." with Open Home. While the first load is on its way it says
  so instead, and the canvas's name too: "Loading 1TQN…" (`loadingWords`: what the runs of `data.load*` and
  `session.open` were asked for, from the press). Why: "Nothing loaded" after a press on Load says the press was lost.
- **Row code**: density, volumes, particles, the other rows and the frames' bar have their code in chunks, asked for as
  the scene first needs them (`SceneCode`). One that cannot load is one line over the tree with Retry ("The density's
  rows could not load", several "Parts of the scene could not load"), in the Log once. Why: rows missing in silence read
  as data that is not there.

### Toolbar

Preset and Styles run `view.open-commands { group, values: { target? } }` (`preset`, `styles`, the look's groups): the
command menu at its group (Command menu), each sentence opened from it on what is picked, by its name: Styles on the
component or the representation itself, Preset on its structure (a preset is a structure's), all when none is picked.
Why: a person styles what they picked. Component options (F-LOOK-1) is the look's params (`LookParams`) as the one form
in a popover under the toolbar, read by `look.get` and again after any other run while open (an undo), each edit a
transaction on its key (`look:<key>`), run as `look.set`: a drag live, one step. Why `LookParams` is exported rather
than `look.set` taking a group: a group param fills the keys left out with their defaults (the manager's `mergeArgs`),
and `look.set` changes only the keys it is given. Search takes the tools' place while it is open; Animation's and the
state tree's buttons (Animation, State tree) are last through both.

Short of room, the words of Preset and Styles go first (their icons, the words their tips; ui's `fitCompact`, measured,
so a larger font counts); the icons stay, all of them. Why: an icon says which button it is, half a word does not.

### Focus

The Focus group (`scene-focus.ts`, with the focus feature), the last root group, beside Measurements:

- **Present** while something is focused, nothing else (the author, 2026-11-26: "the focus menu is prolly too
  overcomplicated"); open by itself. It goes with the focus (Esc, Clear focus): an empty group would offer nothing. Its
  facts: what is focused. Nothing is offered there: what is focused is picked in Entities (a row's Focus or a
  double-click; Add to the focus) or on the canvas. Why: v5's entries and the chains repeated Entities, and three recent
  rows two of which read "1 residue" said nothing.
- **The focused row** first: named once as it is focused, by the words of the row that focused it (an Entities row's: a
  residue's or an entity's label, a chain's with its entity's) or a recent one's, else as v5's focus named it
  (`REA 200 · Chain A`, the model's `label`), never the keyword it was asked by; a refocus of the same target (its
  options) keeps the name, the same atoms focused anew from elsewhere name themselves. Its facts the surroundings'
  radius. A click picks it only (its options in the inspector; the camera stays: a tree row is data, Other rows); Frame
  again (`camera.frame` of the live focus) is its actions' and a double-click's. Keep this view (`focus.keep`) and Clear
  focus (`focus.clear`) trail it too; with a view, Clear focus and reset camera is in its menu (v5's Reset, to the whole
  scene and not to the view before the focus: `focus.clear`, `camera.reset`). Nothing focused any more unpicks it.
- **Recent**: a fold, closed until opened, its facts the count: the focus history but the current one
  (`plugin.models.focus.history`), newest first, each target its own row (never one hidden behind another of the same
  name), same names told apart as Scene tells copies apart (`sceneDisplayLabels`: `heme`, `heme (2)`, the focused one
  counted first; the names kept from when each was focused), at most `RecentLimit` (5); a click picks it only (its key
  `focus:recent:<target>`, the target's identity; its inspector: its name as it reads now, the target printed, its
  residues and atoms), Focus again its actions' and a double-click's, by that key: its place in the history
  (`focus.again { index }`) and its name asked when it runs. Why: a focus between shifts the history, and an index read
  earlier focused another entry under the first one's name. Focused again, the focused row is picked in its place, and a
  keyboard's press in the inspector leaves the focus on that inspector's first action (dom §7); gone from Recent
  otherwise, unpicked (EC-37). One in a structure now gone, or selecting nothing now, is not shown. Keys as every row's
  (Enter picks).
- **Its inspector**: the focused part and its actions in the header (Enter in the options' fields refocuses with them
  and never moves the camera); the focus's options as the one form, from `focus.set`'s own params (surroundings in Å,
  named Radius, showInteractions, frame), each change a `focus.set` of the same target with the other options kept, each
  option an edit of its own key (ui commands §4.8: shown at once, back when refused); the camera stays (plugin › Focus),
  Frame again frames. Then the surroundings' drawing (`focus.behavior.surroundings`, plugin › Focus › Surroundings)
  through the generic behavior commands Settings uses: its switch the options' last row ("Show surroundings",
  `behavior.set-enabled`), and, on, v5's params (`behavior.params`, each change a `behavior.update`) in one closed fold,
  "How they are drawn". Why a fold: what is changed most stands first, not under a wall of drawing params. Why generic:
  Settings lists the same toggle by its category, and one path keeps the two in step.
- **Its inspectors are a chunk** (`scene-focus-view.tsx`, `loadFocusView`), loaded when a Focus row is first picked.
  Why: the app's start carries none of it (−1.9 kB, room for the places model).
- The Selection panel has no Focus card (decided, 2026-11-30): the selection header's Focus is the way in, Scene's Focus
  row the place to keep it.

### Other rows

A structure's Extras group (its `other` group in the tree; v5's "Other" renamed: "features" are the sequence's) holds
its other nodes, its Density, then the extensions' rows (`scene-other-row`, `SceneOtherRowPart`; `scene-other.ts`, drawn
by the chunk `scene-other-rows.tsx`, loaded at the first such row: an app with none never loads it). The extension owns
the row's content; the viewer draws its chrome. Why: the extensions get one look, and a row's buttons are where every
row has them.

- **The switch** (`eye`, one `Transactions.action` on `<row's key>/on`): one press from off to shown, whatever it takes:
  the part's code (a stub's), `eye.first` (a fetch, a computation: a read, beside the lane), then the eye's command, a
  short edit and the one step. The row says what it does from the press's own flush (`eye.working`, "Computing…"),
  pressed again it turns back (the work's signal stops it), a failure puts it back and says why ("Failed: …").
  `ready(on)` false after `first` is an answer, not a failure: the row's `unavailable`, said once. The key is the row's,
  so the loaded entry that takes its stub's place goes on with the same press. Why the parts: a press that waited in the
  lane for a computation held every other edit; two presses for one thing read as a broken eye.
- **Off hides and keeps**: the eye's command hides what was made (its look, its choice), ⋯ › Remove (`remove`) takes it
  away. Why: turning a thing off to look under it must not lose its settings.
- **One row** (`node(on)`): the scene node the eye made is the row; the tree and the search do not list it again, a pick
  of the node picks the row, and the inspector shows the node's whole form (`scene-node-form.tsx`, a chunk: read by
  `scene.read-node`, again at each version, each edit a transaction through its kind's `update`; a node without either
  says "It has no settings.") over the part's `view`. Until the part's code is in, the node is listed as any other. Why:
  the same membrane as two rows, each with some of its options.
- **Nothing made yet**: the inspector says `about` ("Computed here with ANVIL."), what is on its way or why it failed
  (`ViewContent`), its one button Show (Retry) the eye's own action.
- **The Unit cell row** (`UnitCellRow`, `scene-unit-cell.ts`: a part like an extension's, one of `DefaultParts`): a
  structure with a crystal cell (`SceneFacts.spaceGroup`) gets it, its line the space group, its node the `owned` shape
  of the structure's model, however it was made. Why per model: one cell a model, found tagged or not. An `owned` shape
  (a row's own) is not listed under Shapes.
- **Which**: each entry whose `when({ plugin, structure })` holds, asked in the places model; a `when` that returns a
  state is followed, so outside state that changes (a fetched file) shows or hides it (EC-40, EC-222).
- **Unavailable** (`unavailable(on)`, a state of a reason or none; ui tree §4): an answer found only by running leaves
  the row, muted, its description "Not available: <reason>", Open and the eye disabled with it (`refused`, `Eye`'s
  `reason`), its inspector body replaced by the reason; the status line says it once, as soon as it is known
  (`SceneOtherHost.say`: the row drawn with the answer, or the answer arriving while it is drawn, as Assembly symmetry's
  after its eye's fetch); its ⋯ › Hide dismisses it (`SceneOther.dismiss`; forgotten with its structure, so a later load
  asks again). What is cheaply known stays in `when` (`SceneFacts.pdbEntry`: the symmetry row is not offered for a Model
  Archive entry). Assembly symmetry and the PAE are the two consumers: their loaded rows keep the stub's `when`.
- **The row**: its icon (`shapes` without one), its label (cut before its buttons, ui styles §10), its line muted on the
  same line (the switch's words while on its way or failed, else `line`), Open (`panel-right`, the `opens.title` its
  name; disabled with `opens.refused(on)`'s reason) and the eye (off dims the row). Its `opens` (an async one until it
  settles), its load and its removal mark the row busy. A double-click runs `opens` (Enter picks the row). Open and the
  eye are drawn only while their command is composed (as a menu row's); a run that throws is said in the log
  (`struct.place.run-failed`, a warning). What a row keeps (its eye's state, its node, its busy count) goes with the row
  and is asked again when a lazy part's loaded entry takes its stub's place. Its key `<structure>/place:<id>`.
- **Picked**: its inspector: the row in the pinned header, the extension's body right under it (`view`, its context the
  view's with `structure` and `edit`; no second fold titled with the row's label: the header is the row already, and a
  fold is the tree row's inline body's only), and the primary action (`ActionFooter`): `opens.label(on)` when given
  ("Fetch PAE (AlphaFold DB)" before a fetch), else `opens.title`, disabled with `opens.refused`'s reason. The body is
  mounted only while picked; `edit(command, args, ms = 300)` runs once after the last call, and a pending one is
  cancelled as the body unmounts: unpicked, the structure gone (EC-224). A row gone (`when` false, its structure
  removed) is unpicked. Why the body in the inspector: the tree is one row high a row (virtualized, ui tree §1); a body
  of its own height lives where the picked row's details do.
- **A tree row is data**: its name, its line, its eye, its trailing buttons (Open) and its "…" menu; nothing is drawn
  under it (no body, no action row) and a click on it picks it (no action). Its actions are those buttons, the menu, a
  double-click (`opens`), Enter (it picks: the inspector) and the inspector's footer (`ActionFooter`); an extension's
  body is the inspector's only (`view`). Why: an action drawn as a row under the row (PAE's "Open the PAE plot")
  repeated the row's Open and the inspector's, and read as data (the authors: "an action does not belong in the tree as
  a row"). The rule is every Scene row's (the Focus rows too: Focus). **The one exception**: "Show all (N)" and "Show
  fewer" (Long lists) stay rows, drawn as links (ui tree §2, `link`: the action's color, no eye, no menu), a click
  paging the list. Why: they page the tree and act on no data.
- **A lazy part's stub** (Composition) is a row like any other, off: its label, its `about`, its eye or its Open, which
  load it and act in one press. A pick loads nothing; a stub with neither loads as it is picked. One that could not load
  says why ("Failed: …"), the next press tries again. No word of loading, extensions or parts before a press. Why:
  "Loads when opened" is about the code, and what opened it did nothing else.

### Inspector

- **One ratio with the tree** (ui's `ViewSplit`, styles §8.4, as the state tree's, Snapshots' and History's): the tree
  and the inspector keep one ratio of the pane below the toolbar (the tree's part 50 % by default), each scrolling
  inside its part, so folding or opening rows, or what the inspector shows, never moves the divider; the inspector's
  pinned header a step below it on the view's inset. The shared `ViewSplit` is resizable (a drag, ArrowUp and ArrowDown,
  Home and End), so Scene's is (the author asked for one only "if the shell has one"): the inspector's share kept
  (`keptSplit`, the `layout` store's `splits.scene`). Why: the tree hugged its rows, and the divider and the inspector
  moved up and down as rows folded and opened (the author: "i would like to ratio between the tree and inspect to stay
  the same so it the ui doesn't move").
- **Animation** may be in its place, the inspector kept under it (panels.md, Animation).
- **The part under the tree**, one scroll for its body (ui's `PinnedHeader`); the picked node's, else "Pick a row to see
  it here."; a node that goes closes it (EC-37). One `NodeInspector` per picked node, made again for another node and
  for a new definition (its `formShape`: the params, each choice list, the choices not loaded; a type or theme that
  loaded), else loaded in place; the node's params and definition read by `scene.read-node` (plugin › Scene › Read a
  node), again each time its version moves; a read composed under an edit of the node (`scene.read-node`'s overlay: a
  type picked before it loaded reads with no params of its own) read again when the inspector's last open edit ends, or
  at once when none is open and the overlay went meanwhile (its update landed with the version read, the overlay went
  with no new one); the node gone (EC-37) drops a read in flight; never made again under an open edit
  (`NodeInspector.editing`: a drag's transaction, a picker's press), the node read again when the last one ends; a
  second pointer down while a press is open ends that press first (committed), and a press ends at its own pointer's
  release only (`beginGesture`'s gesture passed to `endGesture`; the fields drive both through the inspector's `press`);
  a press open when its inspector goes (another pick, the node removed: EC-37) or its view unmounts is cancelled, never
  committed. Why: a replaced or abandoned press orphaned its transactions (`editing` stuck, `transactions.idle()` never
  resolved). The full form's Type, Color theme and Size theme list the plugin's catalog (plugin › Themes › Catalog), a
  pick of one not loaded registering it first. Why: a form kept from the first inspection never offered what loaded
  after.
- **A pick replaces the inspector when the next one is read**: the one shown stays until the new read lands, then is
  replaced in one write; only an unpick or a node that goes (EC-37) empties it. The volume inspectors' chunk, once
  loaded, draws at once (ui's `LazyPart`: until then "Loading…", a failure with Retry). Why: an empty frame between two
  rows is a state that never existed (picking channel A then B flashed "Pick a row").
- **Header** (`scene-header.tsx`, every inspector's): the node's title (a representation's is its component's,
  "Polymer"; its type is the caption below, B3), its kind muted in a person's words (none for an extension's node: its
  name says it), Rename (a component), Reset before the eye while a param differs from its default (the type, the color
  theme and what decides the drawing kept: a volume's isoValue, `What`: a look paints with its own palette; one gesture,
  one undo step; `inspector-reset.ts`), the eye (an entity's or chain's: `contents.set-visibility`), named as its row's
  (`eyeName`: "Cartoon, Polymer"), what it hides and never the title's component, "…" and the bar (Actions). It stays
  while the body scrolls: ui's `PinnedHeader` (ui shell §3.1), never a sticky row of Scene's.
- **No inspector is empty**: a thing with no form is complete with its header and bar; a group or a section says what it
  holds, counted; a structure shows its facts as plain rows; a measurement its value, its points and its color
  (Selection's own key for the option), the rest of its options Selection's.
- **Source** (a structure's, v5's Source panel: `scene-source.ts`): its type, the structure cell's own definition's
  (`scene.read-node`: the model, its assemblies by id, symmetry mates, symmetry by indices or by assembly), the model of
  several (1-based, `trajectory.get`), and the custom properties that apply (`structure.list-properties`, its rows the
  plugin's `StructurePropertyRow`): each its state or its failure's message, its own params as a form, and Compute
  (Apply once computed) with them. A read overtaken by a newer one is dropped. A type runs `structure.set-assembly` (the
  model, an assembly: the first when none is given) or `structure.set-symmetry`; a model `structure.set-model`; Compute
  `structure.compute-properties`, all as the person's; the node read again follows. A slider among them (the model, a
  symmetry's radius) is a transaction (ui params §4): the structure follows it, the latest value while one is made, one
  step, the one before at a cancel. v5's hierarchy preset is **Build as**, a select of the engine's presets with Apply
  (`structure.apply-hierarchy`, one step): the structure is made again, so the inspector closes on the old one (EC-37).
- **The quick section** (F-REPR-1…3): the type strip (`Segmented`, the common types the node's definition has: cartoon,
  ball & stick, spacefill, molecular and gaussian surface, labelled by the definition, which lists the catalog; the
  surfaces are offered before they are registered, and `representation.update` / `.set` register them on first use: the
  plugin's `LazyRepresentations`) under "Type <current>"; the swatches (the common themes that apply to the structure,
  `themes.appliesNow`, each painted with what it applies to what the node draws, Looks › Swatches; Uniform a dot on its
  own color, `NodeInspector.uniform`: the node's while uniform, else the theme's default; picked, a press opens its
  picker, ui's `Swatches` `color`, the color run at `colorTheme.params.value`, a drag one gesture, Escape the color
  before) under "Color <current>"; while parts' own colors lie over it, a line right under it says so with Clear
  (`NodeInspector.under`, ui's `ViewNote`: `clear-layers` of the kind `color` off this representation, one step), as the
  message of a coloring does (`colors-over.ts`; why: a new coloring seemed to do nothing there); opacity (%) and size
  (×, where the type has a size factor that draws: a molecular surface's is its wireframe's line, so its Size is out
  while only the mesh draws, the full form keeping the factor) as a small form, made again for a new type and for a size
  factor that came or went, never under an open edit (made again when the last one ends; an undo back to a type reads
  the params it had: they and its rows as before the switch). A theme runs `representation.update` at `colorTheme.name`;
  opacity at `type.params.alpha` (÷ 100), size at `type.params.sizeFactor`. A type (the strip's or the form's) runs it
  at `type` with the new type's defaults and what carries over: the params both types have with one default (opacity,
  quality, …; EC-249); a param whose default differs is the type's own scale (`sizeFactor`: a cartoon's 0.2, a
  spacefill's 1) and takes the new type's default, so a switched type draws as Show as draws it (a spacefill from a
  cartoon drew dots); a scale changed on purpose carries as a ratio to the old type's default, within the new type's
  range (a cartoon's 0.4, twice its own, a spacefill's 2); the size theme follows the type where it was the old type's
  default (plugin › Scene › Commands: a spacefill's physical). Its message is a sentence in the person's terms ("Polymer
  shown as Ball & Stick", plugin › Commands › Results). No theme help here: a theme's description, its legend and its
  canvas toggle are under the full form's Color theme (Looks › Theme help). Why (the author, 2026-11-27): the legend
  under the swatches crowded the quick edits; it belongs where a theme's params are.
- **The full form**: a `ParamsFormModel` over the node's own params and definition (`scene.read-node`), drawn by
  `ParamsForm` with an editor registry (`ParamsEditors`; a choice's provider `representation:<type>`,
  `color-theme:<name>`, `size-theme:<name>`); Color theme's help is the viewer's (`help`, ui's param help over the
  engine's: `representationThemeHelp`). Representations have one, and a node whose kind names its update command
  (`SceneNode.update`, plugin › Scene › Kinds: Assembly symmetry's axes).
- **Every edit is a transaction** (ui commands §4.8, params §2–4): a row's edit is one on the node's param at its form
  path (`models.scene.editParam`, `cell:<ref>/<path>`, sent through the kind's update command naming only what changed:
  plugin › Scene › Read a node), a slider's drag live from press to release, one step. The quick section's Opacity
  (÷ 100) and Size are the full form's `type` (one key), so both show one value at once; a type from the strip, the
  Uniform tile's picker the same (the picker's own edit, ui's field §3, one transaction kept until its release: a press
  begun on another theme keeps editing the whole theme, though Uniform shows after its first move; a lost pointer or
  Escape cancels it, and its rollback reads the node again, as `scene.read-node` composed the pending value). The
  header's eye is its row's (`RowEye`, the same key): a parent's (a component, a volume, a particle list) the cascade's,
  a density channel's its stream's (Volume), a leaf's `models.scene.eyeSpec`: the tree's row and the header flip in the
  flush it is pressed (the inspector takes the node at once and reads its params after). The header's line says "some
  hidden" as the row's does. Why: a header reading its node alone said shown beside a row that said hidden.
- **Following**: a change from elsewhere loads into the forms at once, committed ⊕ pending, sharing what is equal
  (`keepSame`), so only the changed rows render (the representative: a representation's full form, over 100 controls
  open at three levels, renders in one frame; an edit typed into a field renders that one row, with at most two writes);
  a row held by its press keeps what is being edited (params §4), every other row follows. A refused edit rolls back
  with its reason. Why no whole-form hold (EC-42's): each row's transaction keeps its own value, so the rest of the form
  needs no wait.
- **The form's rows** are `@molstar/ui`'s: past two levels a group opens as a page with a way back (EC-251); a param no
  editor claims shows its value with "Open where it lives" (EC-248), which opens the state tree at the node and path
  (`view.open { view: 'state-tree', context: { node, path } }`; Back returns to the row), offered only with the state
  tree's commands.
- **Contributed sections**: the `inspector-section` slot, the picked node the context's `subject`. A section's
  `when(on)` (`SectionOn`: the plugin, the subject now) is asked as the subject changes; a state answer is followed (a
  fact computed off the frame), one a thing (cached: each state is followed while the viewer lives); one that throws
  leaves it out, said once (`struct.place.when-threw`). SB NCBR's Charges: a file that carries charges.

### Between the two trees

Scene's rows and the state tree ([panels.md](panels.md), State tree) are two readings of one scene, one shown at a time.

- **On**: the state tree opens at the cell of Scene's pick; with none, as it was left.
- **Off**: its pick is carried to Scene's nearest row, only if it moved while the tree showed: the person picked another
  cell, or a command named one. One still being opened at is no move, and nothing was picked by the visit itself. Why:
  Scene never picks what the person did not.
- **The lower half** is one: Animation on stays on through both, under whichever tree shows (panels.md, Animation).
- **Back**: Scene's pick as it was. Its words follow that row; without one it is "Back".
- **The way to a carried row is opened**: folds, a search, a list past its first few (Show all). What does not lead to
  it stays as it was.
- **A row is brought into view once**, as it is carried (`revealRow`). After that the scroll is the person's: over on
  and off, over another tab.

## Volume

`views/volume/`: Scene's volume rows (`volume-rows.ts`, a chunk loaded at the first volume) and Density rows
(`density-rows.ts`, a chunk loaded at the first structure, with streaming), their words and keys (`volume-words.ts`),
and the volume inspectors (`volume-inspector.ts`, `volume-view.tsx`, a chunk loaded at the first open of such a row).
Scene asks them through `scene/scene-density.ts` (`SceneVolumes`: the chunks, and the tree's questions of a row) and
draws them through `scene/scene-density-view.tsx`; every row is drawn anew when a chunk arrives. Why chunks: the app's
start carries none of it (its budget). Headless like Scene's models; every action a `volume.*` command run as the
person's.

### Rows

- A volume is a node under Volumes, open by default, its facts its grid and voxel size (`plugin.models.volumes`); each
  representation a node under it, named by its type (it has no name of its own), its type's icon, its level in the
  shared unit as its facts, its uniform color set at its mark (Tree, Marks), the eye (`scene.set-visibility`), "…"
  Remove (`volume.remove`). A volume's "…" adds a representation (`volume.add-representation`: Isosurface, Direct
  volume, Slice, Dots). Why named by type: the engine's label is its type and level, which the facts say.
- **The unit** (σ or map units) is one state, `VolumeRows.unit`, the rows' and the inspectors' (the histogram's switch
  sets it). Why one: a level read in two units at once is read wrong.
- **A structure's Density** is a row in its Other group while streaming is offered, on or failed
  (`volume.get-streaming`: EC-119), read again when the structure or its `density` node moves and after each run; a
  first read that fails is a row too where the file says it has a map (`SceneFacts.densityMap`: "could not be read: …",
  Retry reads again), else none: nothing to miss; open by default, its channels (`density-channel` nodes) under it with
  their level in σ and color mark. Picked by its key (`density:<structure>`: it has a node only while on), unpicked when
  the structure goes. Its eye streams and stops (`volume.set-streaming { on }`), "Fetching the density…" from the press
  until its first region is drawn, its row there meanwhile and other edits running; pressed again meanwhile, the read is
  stopped and nothing is left. A region that fails is the stream's (`state: 'failed'`); a turn-on that fails before it
  (the header) leaves no node, so the rows keep it. One that fails over a drawn region leaves the row on: its facts say
  the region before is drawn and why, its menu retries (`DensityRows.isBehind`). Its facts say why, the status line has
  it from the run, and the eye and the menu retry (`{ retry: true }`). Only then: a failed edit of a live stream is the
  run's failure, never the row's, as Retry makes the cells again (the person's levels, colors and view lost). Reads are
  numbered per structure: one overtaken by a later one is dropped. A channel's eye is the stream's
  (`channels: { [name]: { on } }`), so the form and the row agree. The structure's menu offers Stream density while it
  is offered and off. Why off keeps the row: the eye toggles streaming, and a row that vanished would leave nothing to
  toggle.

### Inspector

- **A representation's inspector** is Scene's `NodeInspector` (the update command `volume.set-representation` by path):
  the title its type; the quick section Show as (the volume types with icons, EC-38), the swatches (Uniform; Volume
  Value painted from its color list) and Opacity (no Size: a volume's size factor is a line's, in the form); the full
  form. Between them, from the chunk: a slice's **Axis** (X | Y | Z) and **Position** (a slider and a field, "of N"
  planes), grid mode only (frame and plane are placed by the form), another axis keeping the place as a fraction of the
  grid; the **level** over the histogram (`parts/iso-level`'s `IsoLevelControl`: this marker, the volume's other levels
  quiet) and its level row (the color tile opening the picker in place, the type, the level in the other unit, a field
  in this one that moves with the marker; the same row a streamed channel's, Density); or a direct volume's **transfer
  function** (ui's `TransferFunction`: its control points over the map, the engine's presets, `ColorLists` as palettes),
  both in σ or map units (`LevelUnits`, given to ui's controls: ui names no σ). A level in σ is written relative, in map
  units absolute (v5's two kinds); the field shows σ to three decimals and map units to six digits, and a typed value is
  kept as typed, so it reads back as typed. **Every edit is a transaction** (ui commands §4.8): a marker's drag is one
  on the node's level (`NodeInspector.begin('type:<type>/isoValue')`, the node's param key: Scene's full form and
  `scene.read-node` read the dragged value in its flush), begun at the first move, committed at the release (the
  control's `gesture`, one step), cancelled by Escape or a lost pointer (no step); the Position slider's press to
  release one on the node's `dimension`; a typed level, an axis one-shot. The map read again after each run hands the
  control a copy of the same statistics, which never redraws it (ui's `statsState`): a redrawn control drops the drag
  under the pointer. A curve is one transaction on its own key (`volume-curve:<ref>`), shown at once, sent once the drag
  rests (150 ms, `restingEdit`: a direct volume is made again for a curve; an Undo meanwhile drops it and runs at once)
  and at its release, one step a drag, press or color; a cancel puts the node's own curve and theme back; refused it
  rolls back with its reason; its points inline and its colors the Volume Value theme over the map's range (custom
  domain), so they color the volume.
- **A map's inspector**: its facts on one line (grid, voxel size, σ).

### Density

- **A row's inspector edits what the row names.** A channel's (`ChannelView`): its level on its histogram (Fo-Fc's other
  level quiet and held), its color, opacity and wireframe, shown by the header's eye; the service it streams from by its
  name (its address the tip); its name twice at most, the header's and the histogram's; one line to what its Density
  sets ("Density: Auto, 5 Å ›"). Why (the author): "why can't i edit that particular node in the tree and have to go to
  the parent".
- **Density's inspector** (`DensityModel`): Scene's header (Stream density, Stop streaming or Retry in its bar); off or
  none, said in ui's `ViewContent`; why it failed or could not be read once, above Retry (`DensityRows.why`, the title's
  line then empty), what was read before stays shown; waiting for its first data, "Waiting for density" in the
  histograms' place (EC-116); on, what is changed most first: each channel group's levels over its values' axis (2Fo-Fc;
  Fo-Fc's two, the negative below the mean, EC-115; a drag one run at its release: one step) with the region's histogram
  in the well (`volume.get-streaming`'s, the region read now: the stream is read again when
  `plugin.models.densityRegions` moves, as no node does), then a level row per channel (the map's: its color tile, name,
  level in the other unit, a field in the unit shown that moves with its marker; a typed value one run, written in σ; a
  group's only channel "Level", its name the histogram's title), the unit's switch once, on the first histogram; then
  the form (View, Radius in Å for Auto and Around the focus only, Detail by the server's words). Opacity and Wireframe
  are the channel's own inspector's, once. Why a row per channel: a level is read by its number, not its marker's place.
  The view's params (a radius) and a channel's color and opacity are live, one step a drag: each new radius reads a
  region, the latest while one is on its way. A level, color or eye edit asks the server nothing: the behavior's query
  cache answers the same box and detail and the visuals are made again locally (v5's); only a new view, box, radius or
  detail reads a region. Its defaults are the plugin's (`config.volume.streaming.*`: radius 5 Å, detail 3, 2Fo-Fc at 1.5
  σ, Fo-Fc at ±3 σ).
- **Make the box permanent** (v5's Boxify, `volume.boxify-streaming`): a button under the form while the view is Around
  the focus; the box the focus made becomes the view, shown as "Fixed box" (a View choice that makes the focus's box
  permanent as the button does; any other view leaves it). At work until it is made. A refusal (nothing focused yet) is
  said on the status line. v5's view params under View, each shown for its view: Auto's Selection detail, Around the
  camera's Radius (of the field of view, 0 to 1) and Dynamic detail, a Fixed box's corners (Bottom left, Top right:
  `set-streaming { box }`).
- **Every channel edit is a transaction** on `plugin.models.density` (`edit`, plugin › Volumes › Streaming): a marker's
  drag, a typed level, a color, each form row (a slider's press to release, ui params §2), one step each; the view reads
  the model, committed ⊕ pending, so the form, the markers and Scene's channel row ("2.10 σ") follow a drag in the same
  flush.
- **Rows are keyed by identity**: the channels by name, the groups by their channels' names, each channel's form made
  once and loaded in place, so the slider under a drag is the same element throughout and the inspector never scrolls
  away (ui params §4).

## Particles

`views/particles/`: Scene's particle rows (`particle-rows.ts`, a chunk loaded at the first list), their words, the types
a list can have and the warning's why (`particle-words.ts`), a list's frames as a timeline (`particle-frames.tsx`).
Scene asks them through `scene-particles.ts` (`SceneParticles`: the chunk, which lists have frames, and the tree's
questions of a row); every row is drawn anew when the chunk arrives. Why a chunk: the app's start carries none of it.
Headless like Scene's models; every action a `particles.*` command run as the person's. Its stories are
`Viewer/Particles` (a list with its target, a failed target, frames, a list read by tiles, narrow; the lists made in
code: `@molstar/struct-plugin/testing-picks`).

### Rows

- **A list** is a node under Particles, open by default: its icon (`grip-vertical`: the set has no particles icon), its
  label (the list's), its facts from `plugin.models.particles` ("200 particles · 1 target"; a list read by tiles "48,000
  drawn": the tile count is its inspector's), the eye (`scene.set-visibility`), "…": Add representation › (Spacefill,
  Orientation only for a list with orientations, Fibers greyed "No fibers in this list", Target greyed "No targets in
  this list": EC-375, `particles.add-representation`), Focus (`particles.focus`; a double-click too: a list addresses no
  atoms), Move… (the move tool), Remove (`particles.remove`). Renaming a list is not built: the engine's list cell has
  no label param to write (an open item).
- **A list's name** is its node's, less a format's "(frame N)" (Simularium names each frame's list so) while it has
  frames: its frame row under it says which frame shows (`listLabel`).
- **Under it**, in order: the frame row while it has frames (a `frames` group row keyed `<list>/frames`: the frames'
  `TimelineRow` in its text column, its frames called "Frame"; a pick picks the list, whose inspector holds the
  playback), each representation named by its type (its icon, its color theme in words as its facts, its uniform color
  as a mark, the eye, "…" Remove), the Unit cell (its eye).
- **A failed target** (EC-373): the list's row and its Target representation's carry the warning mark, why in its
  tooltip (the target's issue; several: "2 targets failed"); a press picks the list, whose Targets say more.
- **A list without a cell** has no Unit cell row: the load applies the engine's cell to any list, and a list without a
  box gets its `Null` object (plugin › Scene: `particles-cell` matches only a drawn cell).

### Frames

- A list's frames (`particle-frames.tsx`: `particleTimeline`, from `plugin.models.particles`; a seek
  `particles.set-frame`, one request in flight, the latest wins, EC-111; play and pause `particles.play`, `stop`) are a
  structure's (Trajectory): the frame row, the row in its inspector, the chip and the bar over the canvas (F-PART-4),
  its frames called "Frame". The frame is viewing, never a step.

### Inspector

- **A list's inspector** (`ParticleListInspector`, the chunk `particle-inspector.ts` and `particle-view.tsx`, loaded at
  the first open) under Scene's header (its name, "Particles", the eye): its facts as plain rows (Particles, Format in
  words, Orientations, Entities, Compartments, Fibers, each only when it has some (a "none" row said what it lacks, not
  what it holds), each attribute's range, Cell when it has one; F-PART-8); **Targets**, the quick section: each target a
  row (its name, its source muted: "from the file", "4V4Q · PDB", the file's name, the URL; a spinner while it loads;
  failed, the warning mark and its line why, "Not read from 4V4Q · PDB" (`targetLineText`; the engine reads no reason
  from a source it skips), the issue in its tooltip; "Back to the file's" on a target given a source), picked by a
  click, the first eight and Show all (EC-35); under them the picked target's field (a PDB id, four characters a digit
  first, or a URL: Set or Enter; Open file…), each one `particles.set-targets`, one step; a list of one target shows
  that row and the field; a list read by tiles says "Set by the pack" (EC-374). Then its frames' row (a list with
  frames) and the forms on one pair of columns: **Source** (the format's read params, `particles.read-list`'s
  definition: a change runs `particles.set-source` with that param, the list read again, one step), **Tiles** (a list
  read by tiles: Follow the camera, Particles per step, Draw at most, Occlusion: `particles.set-tiles`), **Playback** (a
  list with frames: Mode, Seconds per pass: `particles.set-options`, viewing). The forms are read again when the list is
  read again or its targets move (an undo), not at each frame.
- **A representation's inspector** is Scene's `NodeInspector` (the update command `particles.set-representation` by
  path): the title its list's name (a representation has none of its own), its kind "Particle representation"; the type
  strip the types its list can have (`particleTypes`: Orientation only with orientations; Fibers, Target and a type the
  engine does not list for it greyed with why: EC-375), the swatches the common particle themes its definition lists
  (`particle-index`, `-entity`, `-compartment`, `-hierarchy`, Uniform), Opacity and Size; then the full form.
- **A cell's inspector**: its kind "Unit cell", Color and Opacity (`particles.set-unit-cell` on its list, a step).
- **Every edit is a transaction**: a row of a list's forms or a cell's is one (`particles:<ref>/<form>/<key>`, sent as
  `set-source`, `set-tiles`, `set-options`, `set-unit-cell` with its gesture: a drag one step); the source form is made
  again only for another shape of params (a definition read anew is a new object), else loaded in place.

## Sequence

- **The band** (`core.top.sequence`, a `stage-top` part; F-SEQ-1): the plugin's one Seq\* viewer
  (`plugin.models.sequence.viewer()`) mounted with Seq\*'s canvas (`@molstar/seq-viewer/mount`), as tall as what is
  described (`bandContentHeight`: Seq\*'s laid-out tracks, its canvas as tall as its content, and the legend row while
  on; Stage, Bands). Only the sequences: the complex as the plugin describes it (plugin › Sequence, Band: one row, a
  block a chain named by its chain id on the ruler's line with the residue numbers (one compact row: Seq\*'s
  `blocks.labels: ruler`, the plugin's viewer's config), the ruler on top, then the residues, a box each with its letter
  where it fits, then the secondary structure; no label column: the tracks are named Ruler, Residues and Secondary
  structure in the inspector), no head, and one control of its own, there only while it is zoomed: Seq\*'s fit control
  at the rail's end ("Show the whole sequence (0)", `fitControlMount`); what it shows is set in the Sequence node's
  inspector. Hover, selection (the canvas's click model: a click adds, one on a selected residue removes it, Shift
  extends; plugin › Events › Bindings) and focus are linked by the plugin's adapter. Its code is a chunk
  (`band-view.ts`) loaded at its first show: nothing of Seq\* in the viewer's start. Why no other controls: the canvas
  stays clean (the author: the sequence's settings belong in Scene); why this one: a zoomed band had no way back a
  person finds (a double-click on the rail). Why these tracks: the band is the agreed one (the author), kept in a
  section of its own above the canvas rather than over it.
- **Ink** (`inkProperties`): drawn on the canvas, not on a card: the band's element carries the canvas's color
  (`StageModel.ink`) as Seq\*'s `--msui-bg` (the view's background) and `@molstar/ui`'s well on content's own color as
  `--seq-track` (`--msui-surface-well`: that color under the theme's text at its `--msui-well-mix`, light 8 %, dark 14
  %, high contrast 20 %; Seq\*'s wells, a quiet rounded place a track), its theme as `data-msui-theme` (the text, accent
  and residue colors of that theme); Seq\* reads its token table from them at the mount and again as they change (it
  follows the colors around it). In a high contrast UI over a dark canvas the ink is high contrast too (ui stage §2).
  Why a tint of the canvas's color: the well is that color a little lifted, whatever the background (the author, Gate 1:
  text at 8 %); why the mix a token of the surfaces: a dark theme needs more (the author, 2026-12-01: dark wells "really
  bad").
- **Join**: the canvas's, as the stage's overlaid band is: on the stage's color, no panel's surface or shadow, its view
  bare (the band's `band.bare`, ui shell §2.1: no padding around it); the band's element pads nothing: Seq\*'s frame
  insets the wells 8 px from its edges, the stage toolbar's inset from the canvas's edges (the author: "the
  padding/margin around the sequence is bigger than for the toolbar"); any padding it is given is counted in
  `bandContentHeight`. Its element fills its pane however tall it is resized (it grows, never shrinks): one background,
  the band's, below its tracks too. The splitter between them still resizes it. Why: the band is the canvas's, as the
  stage's overlaid band is (`@molstar/ui`'s Stage › Split › Sequence Overlay).
- **Hover label**: a residue hovered in the band shows the canvas's hover label (its lines the plugin's hover from the
  `sequence` surface), at the stage's corner or beside the pointer as the label's setting says (beside it: kept inside
  the stage, under the band). The band's pane is outside the stage's element, so its pointer is relayed by the shell's
  band (`relayHover`, ui shell §2.1 Bands): its moves (the last one a frame) and its leaving dispatched from a hidden
  hover source in its stage, as the stage's own; the band unmounted relays a leave. Why one label: the band and the
  canvas name a residue the same way, in one place.
- **Brush** (`BandBrush`): the ruler's rail, always shown (Seq\*'s `navigator.rail.atFit: shown`, the plugin's viewer's
  config: drawn at the fit as at any zoom, a hover growing it), is the band's range brush: a sweep along it zooms to
  that range, its window's grips zoom, its body pans, a double-click fits. Seq\*'s `navigator` behavior, registered on
  the plugin's viewer (`viewer.extend`) while a band is mounted and undone when it goes. Why here: the plugin composes
  Seq\* headless (its entry has no navigator), and the gestures are the mounted view's.
- **Scrolling**: the band scrolls only past its height (its pane's scroll area, one scrollbar, in a gutter of its own);
  a plain vertical wheel over it is the page's otherwise (Seq\*'s `pointer.verticalWheel: page`, the plugin's viewer's
  config), the horizontal and Shift wheels pan it, the modified zoom. Why: a band that fits never takes the page's wheel
  (the author: scroll past a height only).
- **A ring** (a SeqViewSpec's) fits the most the band may be tall, its cap or the size the person keeps
  (`ViewSurroundings.mostHeight`, Seq\*'s `setMostHeight`), so it is always seen whole: a larger window or band shows it
  larger. Why: past the cap it was cut at its foot.
- **Text** (the Sequence node's Style: Tracks, Text; the row's "…" Style too): the text wraps whole groups of 10 across
  the band's width, its column centred, and fills the band's height as it is resized (its pane's height less its inset
  and legend, Seq\*'s `setFillHeight`, read at a resize): past it its lines scroll inside, one scrollbar, Seq\*'s; a
  text shorter than the room is its own height (one line, one line's). Compact, Text's option (a switch under Text in
  the inspector, an item right under Text in the "…" Style while Text is the style; style `compact`; kept across another
  style and back to Text, never saved), is the same text in Seq\*'s compact density (shorter lines). Why an option: two
  kinds of band, the author (2026-12-01): "should be option of text, not a separate category". The inset is read at the
  mount and at each ink, never a frame; the legend row takes no room while off.
- **Legend**: off by default (`plugin.models.sequence.legend`; the author: legends off by default); while the Sequence
  node's Legend is on (`sequence.set-legend`), Seq\*'s legend of the band's colors in a row under the tracks
  (`mountLegend`, compact, horizontal), in the band's ink; off, the row is empty.
- **Lens** (`band-lens.ts`, plugin › Sequence, Lens): the band's viewer given Seq\*'s lenses, as
  `plugin.models.sequence.lens` says at each moment; only over Tracks (lines of text are read as they are). At the
  pointer it is a surface of the UI's, a pin (`P`, a key no other command of Struct\* has) one of its own; under the
  tracks it is a row of the band in the band's ink, with no frame of its own, counted in `bandContentHeight` as the
  legend row is (`bandRow`). Beside it a column of what each track says. A hover in one, pinned too, lights the 3D
  residue and a click selects it. On a page too narrow for a pin and a lens side by side the pins are their lines alone
  while the pointer's lens shows (Seq\*'s), and the hover label gives way to it (Hover label). Another place makes the
  lenses anew: its pins close. Set in the row's "…" (Lens: Show, Values, the size in residues, the place) and the
  inspector.
- **Defaults** (`sequenceBandShown`): shown while the style is not `none` and a SeqViewSpec is loaded or the followed
  structure has polymers (EC-44: none, no band and no Sequence node) and a chain shown (EC-124: chains none, no band
  until one is shown); past the size gate the node says "whole chains", muted (EC-125).
- **Its room from the build on** (`sequenceBandRoom`): it stands, empty, from the moment a load that the band will
  follow builds a structure with polymers (`models.sequence.coming`), at the height its tracks will have
  (`sequenceBandHeight`: 98 px for the default ones, 36 for each after them, a prediction's confidence), until its
  content says; its code is asked for then. A track whose part or data is on its way has its row in the picture too
  (plugin › Sequence › Tracks). Not known before it is drawn: text, chains apart, a legend, a SeqViewSpec. Why: the
  canvas moved three times (96, 32, 98 px), up to two seconds after the structure was on it; now once, before it is, and
  the tracks are there as soon. A ligand or a volume moves nothing.
- **The Sequence node** (Scene's `sequence` group row): its facts on its row ("3 tracks · auto": the tracks shown,
  `auto` while `sequence.behavior.follow` is on, "whole chains" past the gate), its eye the band (`sequence.show` this
  structure or none, at what was asked last: on while the band is being made; from style `none`, `tracks` first), its
  "…" F-SEQ-3's menu (Add track, Style, Letter colors, Chains with Every chain apart, Ligands and water: a toggle a
  kind, `menuitemcheckbox`, Ligands, Ions, Water, Sugars, each `sequence.set-kinds` with the band's kinds with or
  without it, then Everything, `sequence.set-everything`; Follow automatically, Legend, Numbers: Sequence or Author,
  `sequence.set-numbering`, what the ruler counts by; Lens), a pick its inspector (the picked key
  `<structure>/sequence`, unpicked when the structure goes, EC-37).
- **The inspector** (`SequenceInspectorModel`, the chunk `inspectors.ts` loaded at the first pick): its header
  (Sequence, the facts, the eye); then Style (Tracks, Text: `sequence.set-style`, the view's; under Text its Compact
  switch), Letters (a select: Plain, Residue classes, Hydrophobicity: `sequence.set-colors`; a scheme of long names,
  ui's styles §5), Chains (All or None as a strip, its value "2 of 4" while picked by hand; a search by chain id, label
  or author; the checklist, virtual, as tall as its rows up to half the inspector (ui's `listHeight`, at least seven
  rows), a row a polymer chain with its entity muted, `role="checkbox"`; Every chain apart) through one
  `sequence.set-chains { structure, chains, apart }`; then the kinds, a switch each (Ligands, Ions, Water, Sugars:
  `sequence.set-kinds`, a chip a unit after the chains; the ligands on by default; Everything is the menu's); then
  Follow (`sequence.follow`), Legend (`sequence.set-legend`), Numbers (Sequence or Author, the ruler's:
  `sequence.set-numbering`) and Lens (`sequence.set-lens`; while on, its Values, size and place); then the tracks in the
  composition's order (the built-ins, then extensions' by order), an eye each (`sequence.add-track` at the band's end,
  `remove-track`), "N hidden" and Show all (one `sequence.set-tracks`, one step). The document's edits (chains, tracks,
  colors) are steps of the one stack (F-HIST-2). Why a search and a virtual list: a structure of 1,000 chains is usable.
- **An ensemble** (EC-349): one Sequence node for the group is not built (no group row yet: `packages/struct/TODO.md`).
- **The toolbar's Sequence item** (More): Scene opened at `sequence` (`view.open { section: 'sequence' }`), the band's
  structure's Sequence row picked (else the first shown), its inspector below (the author, 2026-11-30).
- **`mountSequenceBand(plugin, element)`**: the band alone on any element (Parts a custom UI can mount alone), its chunk
  loaded at the mount (`lazyView`: "The sequence could not load" with Retry, as in the viewer); `dispose()`. `fit`: a
  ring in it is seen whole in the element's own height (less its padding), follows it, and is in the middle; off by
  default, as an element with no height of its own is as tall as the ring, which would then bound itself. Escape on it
  runs the plugin's (`focus.escape`) while something is focused or selected.
- **`mountSequence(element, what)`** (`mount-sequence.ts`): a `mount`'s view, the band of its structure, or what Seq\*'s
  own takes (letters, a SeqViewSpec: seq-viewer's `mount-sequence.md`), whose code is loaded then. Of a view: the band
  is there while `sequenceBandShown` says so, as the viewer's pane; `update` is refused (the view is updated, and the
  sequence follows); the view's `dispose` ends it (`endWithView`). **One a view**: a plugin has one Seq\* viewer, which
  a second band would take from the first, so a second is refused. `ready` waits for `view.ready`; `ok` only with a
  sequence there, else `no-sequence-shown` after what the view said. A `mount` loads the sequence's code only then
  (`config.sequence.onDemand`, plugin › Sequence). A mount without the feature `Sequence` is a failed `ready` that says
  how to make one with it. A part or any other object is refused at the call, naming `mount`.
- **Left out** (`left-out-rows.tsx`): a track that could not be read or drawn (`models.sequence.leftOut`) is said in a
  row under the band, its message and the issue's `action` as Retry; the row goes when the track draws or is taken out.
  The band's height counts it. Why: a track that is not there looks like one that was not added.

## Trajectory

- **The frame row** (Scene's `trajectory` group row, first under a structure while its frames model counts more than
  one, EC-110): `@molstar/ui`'s `TimelineRow` in the row's text column (`framesTimeline`: the frame and count from
  `plugin.models.frames`, play while `models.trajectory.playing` is it; a seek `trajectory.set-frame`, one request in
  flight, the latest wins, EC-111; play and pause `trajectory.play`, `stop`), its frames called "Model". A pick shows
  its inspector: the header ("Frames of 1CBS", "Model 3 of 10" muted), the row, then one form: Mode (Loop, Palindrome,
  Once: `trajectory.set-options { mode }`), v5's Direction (not a palindrome's), Timing (Fixed, Computed, Sequential)
  and its rate (Seconds per pass, Target FPS or Max FPS; `playbackParams`, `views/trajectory/frames.ts`, the one form
  Animation draws too), and with a box, Periodic box (Molecules whole, Into the box, No jumps, As in the file:
  `trajectory.set-periodic`, a step).
- **Over the canvas** (F-TRAJ-3, `framesChrome`): what plays (`framesPlayer`: a structure's frames, else a particle
  list's: one player at a time) while its row is on screen (Scene the open, unfolded panel, no card), a chip in the
  bottom row (`trajectory`: "Model 3 of 10" or "Frame 3 of 40", which opens Scene, and Pause); otherwise the full bar in
  the top-left corner: a `PlaybackDeck` with the frames' row and, in the row's `actions`, the playback options' menu
  (the mode, the periodic box when it has one; a list's mode `particles.set-options`, read by `particles.read-list`). A
  story's bar holds the corner first: the frames keep their chip then. Why: one place for what plays, the stop always in
  view. The row's content, the chip and the bar are a chunk (`frames-views.tsx`) loaded at the first frame row or play;
  where they show is decided eagerly (`frames-bar.tsx`).
