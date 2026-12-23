# UX principles, Part A (interaction): the canvas first, one grammar on every surface, every action a command

Written before the mocks were reworked (the author, 2026-11-24: "maybe we write the ux principles first before we
continue with the mocks?"). Part B, the visual language (labels, spacing, hierarchy, emphasis, controls, rows, surfaces,
words), is [visual-language.md](visual-language.md); both are played in [views.md](views.md)'s mocks.

## Intent

What the Struct\* viewer feels like, written as rules a lane can follow and a reviewer can check: how its surfaces share
one interaction grammar, how every state is drawn, how it reads at every width and in both themes, and how it renders
the hard cases (a command with its own form, a scene panel with a thousand rows). They sit on `@molstar/ui`'s
foundations (tokens, type, density, the shell, the stage, the command layer) and add only what a molecular viewer needs;
where `@molstar/ui` has a rule, it holds here and is not restated.

Every rule here is the viewer's default UI's (`@molstar/struct-viewer`). The plugin (`@molstar/struct-plugin`) holds the
models and commands each rule rests on, so a host's own UI inherits the behavior (what hover means, what Undo restores)
without inheriting the look.

## Precedents

- **`@molstar/ui`** (its shell, stage, status, commands and forms specs): taken whole: one docking model (panels dock
  beside the canvas, never over it), the rail with head, strip and foot, the command menu (its button in the corner, the
  menu centred as a modal), the stage's
  chrome over the canvas (toolbar, hover label, empty mark), the status line, the glass splash, compact below 720 px
  (configurable: `layout.compactBelowPx`) of the viewer's own width, one polite live region. Not taken: nothing;
  additions are proposed in `packages.md`.
- **Seq\***'s UX foundations: taken: the interaction matrix as the place every gesture is decided, one grammar for
  select, extend, add and remove, and focus; the sequence band follows its grammar inside the band. Not taken: its
  data-ink rules (color, type for letters), which are the band's own.
- **Desktop 3D tools** (Blender, PyMOL, ChimeraX): taken: the handles' gestures (screen-plane move, axis slide, ring
  turn, trackball inside), typed commands as the expert's path, a command line reachable everywhere. Not taken: modal
  tools that change what a click means without showing it (the Select mode here always shows on the canvas).
- **Productivity apps** (Figma, Linear, VS Code): taken: a command palette that is the index of everything, keys shown
  where commands are, Undo instead of "are you sure?", inspector beside the outline, contextual bars that appear with
  what they act on.

## Decision

### 1. The canvas first

- **The canvas is the work; chrome yields to it.** Panels dock beside the canvas (the shell's rule) and the canvas ends
  where they begin; nothing but the stage's own chrome sits over it: the toolbar, the hover label, the status column,
  the selection bar and the trajectory bar (the stage's bottom row), the empty mark. The sequence band and a stage pane
  are panes of the split stage beside or above the canvas (resizable, never over the structure); a stage pane opens in
  the rightmost panel's place or floating, never as a third column. Why: a panel over a structure hides what it is
  about; the camera frames the visible canvas, so docking never hides a molecule.
- **Chrome appears with what it acts on.** Camera tools once something is loaded, the selection bar while something is
  selected, playback when there are snapshots or frames, the trajectory bar while frames play. Nothing is shown greyed
  for a state that does not exist yet. Why: an empty viewer is the splash and Home, not a cockpit. **The rail is the
  exception, and stable**: Scene, Selection and Snapshots stay on it with nothing loaded, each with its empty state
  (`viewerSpec.rail.hideEmpty`: off), so the hand's path to a tab never moves.
- **The glass splash is the one empty state of the canvas.** The viewer's `GlassEmptyMark`: after the stage's wait
  (empty and idle; a load never flashes it), reduced motion as one still frame, a click on it gathers it again. No other
  mark. Why: the author's "use only the glass version".

### 2. One grammar on every surface

- **Hover highlights the same thing everywhere.** Hovering an atom in 3D, a residue in the sequence band, a row in the
  scene panel or the selection tab, a level in a histogram, a point in a measurement list lights the same atoms on every
  surface that shows them, and the hover label names it in the same words. One model (`plugin.models.hover`) holds it.
- **The selection is one set**, shared by every surface (`plugin.models.selection`): what the canvas, the band, the
  selection tab and every command's `selection` target mean is the same thing. Changing it anywhere changes it
  everywhere, and it is never an undo step (it is viewing, as the camera is); it has its own short history instead:
  clearing it offers Restore (`selection.previous`).
- **Two click modes on the canvas, the mode always shown there.** Interact (the default): a click focuses, a modifier
  selects; Select: a click selects, a double-click focuses. Why: a stray click never changes the selection, and "look
  at this" is one click. The toolbar's Interact / Select button shows the mode and the picking level; in Select mode a
  one-line hint over the canvas says so (with ⌘K for the command menu), never a card. A host may keep one mode only
  (`config.interaction.modes`).
- **The gestures are the same where the thing is the same** (the matrix below): click selects (in Select mode on the
  canvas; always on the band), Shift+click extends (from the last pick; with none, a plain add), Cmd/Ctrl+click
  toggles (in both modes), double-click focuses, right-click opens the atom menu, Escape clears from the inside out
  (never the camera). A surface that cannot do one says so in its matrix cell, never silently does something else.
- **Focus is the camera's subject**, shared (`plugin.models.focus`): focusing frames the target in the visible canvas
  (below the band, beside the panels), and the focus history goes back. Focusing what is focused changes nothing.
- **Objects and atoms are told apart.** A scene panel row is an object (a structure, a component, a representation): a
  click picks it for the inspector; its atoms are reached by its menu (Select this, Focus) or a double-click (focus).
  Atoms are what the canvas and the band pick. Why: picking a row to edit it must never lose the selection.

### 3. Every action is a command

- **Everything the UI does runs a command** of the plugin (`plugin.commands`), with the same id, title and params a host
  or a script uses; a button is a command's face. A view never changes a model directly except the view's own
  presentation (a fold, a scroll, a search text). Moving between views is a command too: a rail press, Back, Pop out
  and Dock run `view.*` commands (a `view` effect, never a history step), so a host's own rail does the same.
- **The command menu is the index of everything.** Every command is findable there by title or alias, with its key, and
  says why when it cannot run. Buttons and menus show the same key and the same reason. Why: one place to learn, and a
  host that removes a command removes its key and its buttons with it.
- **Every view is reachable from what it shows.** A thing with a view of its own elsewhere (a PAE matrix and its plot, a
  trajectory and its player, a measurement and its row) has an Open on its row in the scene and a command in the menu;
  the view names its thing and leads back to it. Why: a person finds a plot by the data it plots, not by knowing which
  toolbar button holds it.
- **A family of commands opens the command menu at its group.** A visible button that names a family (Preset, Styles,
  Show as, Color by, Select, Measure) opens the
  command menu filtered to that group, in its usual place (centred, a modal: the author, "it might end up being too
  small"; an anchored menu was weighed and set aside for now), with search and keys as everywhere; Escape or Backspace
  on an empty search steps out to every command; it never grows its own
  picker. **The one exception: the selection bar's Color** opens the Selection panel with its Color section expanded
  (`view.show-section`; the author: "one (or few) exception to the rule of bringing up the command menu. instead the
  button should navigate to the selection tab and expand the appropriate panel"): the choice is made where its layers
  are, and the command menu still lists the same commands. The bar's Show as opens the command menu at its group, like
  every other family. Actions from the summary's menu that need input (Make a component, Measure, Clip…) open their
  section ("…" on the label). A one-off action runs its command directly. Why: the families grow with extensions and
  settings, and one picker to learn is shorter than many (the author: "many things should open the command menu").
- **Commands read as sentences**: params inline, completions, the defaults said, a Run. A command whose params need
  their own UI supplies a form (rules in section 7).
- **Results are words.** Every run says what it did in one line in the status ("Shown as cartoon: 2 components"), what
  it could not do and why, and offers Undo where it applies; an Undo says what it undid with Redo ("Undid Hide the
  water · Redo"). A cancelled run says "Cancelled …" and is not logged; a failed task's message has Show (the Log).

### 4. Direct, reversible, never asked twice

- **Undo instead of confirmation.** A step a person takes runs at once and is undoable; no "are you sure?". Only what
  cannot be undone asks, inline and once, in the place it was asked (Clear everything; forgetting kept data; a session
  open replacing a scene with unsaved changes). Why: dialogs train people to click through them.
- **A drag is one step.** A slider, a handle, a level marker, a reorder: previews while held (transient), one commit on
  release, one undo step.
- **What Undo restores is fixed and said**, in one place: plugin-context.md's undo table (the scene, the look,
  components, measurements, cuts, the sequence's document, opening a session; never the camera, the selection, the
  focus, the mode, the frame shown, a snapshot step applied, the snapshot list's edits, the layout). What is not undone
  has its own short history where losing it hurts: the selection (Restore, `selection.previous`) and the camera
  (`camera.back`). History rows say what each step changed.
- **Desired state, not toggles, underneath.** A command takes the state wanted; asking twice changes nothing and makes
  no step. Buttons may toggle; they send the state wanted.

### 5. Progressive disclosure and density

- **The first layer is the common case.** A row shows its name, one line of facts, its eye and its menu; the inspector
  shows quick settings (type, color, opacity, size) above the full form; a load form opens with the one field it needs.
  Options fold under "More options"; a fold's head says what changed, never what did not (visual-language.md, B3).
- **Nothing the old view had is lost.** A view that replaces a v5 control keeps every parameter, option, default and
  example reachable, behind a fold if need be; a more capable sibling (Prism's clipping and move) is the bar where one
  exists. Why: the author, 2026-11-26: "we should not lose 'fidelity' of the details that already worked well in V5".
- **One density, stepped by room.** `@molstar/ui`'s compact density for panels (one-line rows, 28 px desktop, 44 px
  touch; configurable: `viewerSpec.density.rowPx`), the rail stepping by its own height, the toolbar folding into one
  menu on a narrow stage. Nothing scales text to fit.
- **Numbers are figures** with their unit and thousands separators ("3,624 atoms", "1.5 σ", "0.78 Å"); identifiers in
  Mol\* words ("A 120", "REA 200 | A", "Model 3 of 10", 1-based for people).

### 6. Every state is designed

- **Empty, loading, partial, error and crowded are each drawn**, for every view, with a mock (views.md's Defaults). An
  empty view says what would fill it and offers the command that does ("Nothing selected. Turn on Select mode or type a
  target."). Never a blank pane, never a spinner without a label.
- **Feedback within 100 ms.** A press shows its effect, or its pending state, within a frame or two; work past 500 ms
  (configurable: `config.reporting.tasks.showAfterMs`) is a task in the status column with its label, progress when
  known, and Cancel (which aborts the run's signal: no `*.cancel` command). Previews (palette rows, pure presets, the export frame; under `config.preview.maxAtoms`) wait for a
  rest (80 ms, 250 ms; configurable: `viewerSpec.menu.browseDelayMs`, `viewerSpec.export.frame.restMs`), never for each
  keystroke.
- **Failure says what and what next**: the code's message, a hint, the place to go ("Open the Log"). A partial result (a
  session opened with three parts missing) succeeds with its count and the first reason.
- **A command's failure is posted to the status line**, never inline (the author, on Home's "No entry 9XYZ in PDB." under its form: "the errors should appear in the notification area consistently instead", then "also move errors to the notification area"): the message, the hint as its muted detail,
  its actions (Retry, Show) as buttons, staying until dismissed; the form it came from keeps its values and its height.
  Only a check on what is typed before anything runs stays at the field, and a failure that is a thing's lasting state
  (a failed cell, a failed stream) stays as a mark on its row, its message posted once when it happens
  (visual-language.md B9).
- **Long and many are normal**: long names are cut after a whole word with "…", with the full name in the tooltip; lists past a screen
  are virtual; groups past a handful show the first few and "Show all (N)".
- **A tooltip, once shown, follows the pointer within its group**: moving to the next item of the same tooltip group
  (a toolbar, a menu, a list's or a tree's rows, a tab strip) shows its tip at once, never hiding and waiting out the
  delay again; the first tip of a group waits, and so does a tip in another group or one with none; the wait returns
  after a short pause off the group. Why: a person scanning a toolbar or a list reads tip after tip, and a delay on
  each makes the scan slow; a tip that appears at once on an unrelated part, when the pointer only passes over it,
  is noise (the author, 2026-11-25).

### 7. Custom UI inside commands and rows

The rules a command form or a row contributed by a feature or an extension follows, so a host's addition looks native
(EC-1 to EC-13, EC-30 to EC-46, EC-222 to EC-227, EC-248 to EC-251):

- **One form, one registry, every surface** (F-CMD-17, F-CMD-18; [commands.md](commands.md), Parameter UI everywhere): a
  param looks and behaves the same in the command menu, the inspector, Settings and a card; a command, a provider (a
  representation, a theme), a field format or a param type may bring its own editor, and it shows wherever that param is
  drawn. A provider without one gets the generic form (EC-250); a param no editor claims says where it is edited, never
  "unsupported" (EC-248); a fold nests two levels inline, deeper ones open as a page within it (EC-251); "Show all"
  stays open after a search. Edits from any form are commands.
- **A command's own form sits under its sentence** in the palette, at the palette's width, with the sentence's input
  keeping focus and keys; Tab moves into the form and back, Escape steps out to the list. Its params are not offered a
  second time as fields. A form never opens a dialog of its own (EC-1).
- **Non-flat params get a full form, not a guess** (EC-2): a group, a mapped union or a list opens as `@molstar/ui`'s
  params form in the palette's Options fold (its head muted: "3 changed" or nothing), the sentence's flat fields above
  it; a command never runs silently at defaults the person did not see.
- **A select whose default is the empty choice is asked**, never pre-filled (EC-3); a file param is a picker and a drop
  target (EC-4); a target field reads targets and shows the query language only while the text is a query (EC-5).
- **A command opened from a button, a key or a row** opens the palette on that command alone, prefilled with its subject
  (the row's structure and component); Escape closes it, there is no list to go back to (EC-7).
- **A failed run keeps the sentence open** (EC-8), its error in the status line with Retry (section 6, visual-language.md B9);
  a check of the typed text (a format, a field) stays under the sentence before it runs; a command that cannot run is listed greyed
  with its reason, and picking it says the reason above the list (EC-6).
- **A highlighted row previews** in 3D and says its count after a rest (EC-13); moving on clears it.
- **Rows are one height.** A contributed row has a label, one line, an optional eye and a menu, the same as the built-in
  ones; a row that has nothing to say for this structure is absent, not empty (EC-40, EC-222). A row whose data is
  fetched shows a quiet Loading line in its place (EC-223).
- **The inspector is the row's editor**, below the tree at a fixed height that scrolls inside: facts, quick settings,
  the full form, contributed sections. An edit in flight is never overwritten by a change from elsewhere; it is applied
  or dropped, then the form shows the new values (EC-42, EC-224). A picked row whose node goes closes its inspector
  (EC-37).
- **Type changes keep what carries over** (EC-38): changing a representation's type starts from the new type's defaults
  except opacity and color theme where the new type has them; the form re-renders for the new shape in place, with the
  focus kept on the type control.
- **Names that collide are told apart** (EC-32, EC-33): two "1CBS" read "1CBS" and "1CBS (2)" in rows; commands opened
  from a row carry the node's ref, never the label.
- **Many and lazy children** (EC-35, EC-36): an entity or chain list computes on first expand with a Loading row; past
  eight children (configurable: `scene.showAllAfter`) the first eight and "Show all (N)"; the tree is virtual and a
  one-node change costs one row.

### 8. Keyboard complete

- **Every view works without a pointer**: the rail is a tab list, trees are ARIA trees with roving focus over virtual
  rows, menus follow the menu-button pattern, cards trap and restore focus. Everything the canvas does by picking can be
  done by a typed target (select, focus, measure, clip, move by numbers).
- **Keys are commands' keys**, scoped (global, canvas, a panel; the nearest wins), shown wherever the command is, and
  remappable in Help (a remap is `settings.set`, and the keymap follows; a conflict names the command that runs). Keys
  never fire inside a text field except Cmd/Ctrl chords; only the viewer owning the focus
  reacts (two viewers on a page, EC-240).
- **Escape closes the innermost thing**, one per press: a menu, then a tool, then a card, then the panel; then the
  selection (with Restore); never the camera.

### 9. Every width, both themes

- **Compact below 720 px of the viewer's own width** (the shell's rule, never the window's): panels become a bottom
  sheet, cards open in it, the stage keeps the status and the selection bar, the toolbar folds (EC-200, EC-201).
- **Embedded** (a viewer in a page) only when the host asks (`viewerSpec.layout.mode: 'embedded'`), never by size: a
  small viewer is compact. Embedded: the rail starts hidden behind the corner's star, nothing opens at start, the
  layout is not kept.
- **Light and dark are both first-class**; the chrome over the canvas takes its ink from the canvas's color, the panels
  from the UI theme. Every mock is played in both.
- **Accessibility targets**: WCAG 2.2 AA: text and controls at 4.5:1 (3:1 for large and non-text), targets of 24 px (44
  px compact; configurable: `viewerSpec.targets.minPx`), no meaning by color alone (marks also differ by shape or
  weight), reduced motion honored by the shell, the splash and the camera, a text alternative for the canvas (what is
  loaded, selected and focused), one polite live region. Dragging has a single-pointer and a keyboard alternative (Move
  up / Move down in a row's menu, Alt+arrows).

### 10. Motion

- **Motion explains a change, never decorates.** The camera animates to a focus or a reset (cut under reduced motion);
  panels and cards slide at the shell's durations; the splash gathers; nothing else moves on its own. A playing thing (a
  trajectory, a snapshot show, a spinning camera) always has its stop in view.
- **Each move has its easing**: what enters eases out (it arrives and settles), what leaves eases in and is faster
  (it gets out of the way), what moves or folds in place eases in and out, a loop or a progress runs linear; the UI's
  tokens and their uses are `@molstar/ui`'s (styles, Motion). **A camera move eases in and out, never linear**: a
  linear move starts with a jerk and stops dead, and the eye loses the molecule (the author, 2026-11-25).

### 11. Naming

- **Words people use**: "Show as cartoon", "Color by chain", "Make a component", "Focus", "Clear"; verbs on buttons,
  nouns on tabs. Mol\* terms where they are the field's (assembly, entity, chain, component, representation); never an
  implementation's (cell, transform, ref) in the default UI except the state tree panel, which is for experts.
- **One name per thing** across the rail, the palette, menus, the status and the docs; the command's title is the
  button's tooltip.

### 12. One visual language

Part B, [visual-language.md](visual-language.md): the viewer's look is `@molstar/ui`'s foundations applied strictly,
with the viewer's rules on labels (only where a control's content does not name it), spacing (the grid, nothing
touching), hierarchy (titles say what a thing is now; folds neutral with terse meta), emphasis (one accent per surface,
for acting and the picked item), controls (only `@molstar/ui`'s, the one that fits the param), rows (the selected state,
no accent edge, no rounded box), surfaces (flat, no boxes inside; only what floats is rounded), words, and the Visual
checks and lint-able subset every mock and view is held to.

### Core tasks, counted

The tasks a person does every day, with the default UI's steps (a step: a press, a key or a typed field with Enter). A
design that adds a step to one of them says why; the novice pass times them.

| Task                         | Steps | How                                                                                                                          |
| ---------------------------- | ----- | ---------------------------------------------------------------------------------------------------------------------------- |
| Open a PDB entry             | 2     | Home's field (focused on an empty viewer): type the id, Enter                                                                |
| Color a chain                | 3     | right-click a residue of it: the atom menu, "Color chain…", a swatch (the menu offers the hovered residue, chain and entity) |
| Show a ligand's surroundings | 1     | click the ligand (Interact mode)                                                                                             |
| Measure a distance           | 3     | the Measure tool (M, the toolbar), click the first atom, click the second                                                    |
| Hide the solvent             | 2     | the scene row's eye on "Water"; or the selection bar's Hide after selecting                                                  |
| Make a figure                | 3     | Export image (mod+E), a size preset (or a print size), Download (or Copy)                                                    |
| Save and reopen              | 1 + 1 | mod+S saves the session file; mod+O opens one (or drop it)                                                                   |
| Share what I see             | 2     | Share, Copy link (an entry and a view; a session stays a file: features, F-SESS-10)                                          |

### The interaction matrix

What a person acts on, against the verbs (§interaction-matrix): each cell is the gesture or key and the command, or
**no** with why. A design that adds a surface or an action fills its row and column; a slice plan names the cells it
builds, and a cell is built when a test names its gesture.

|                                                                               | hover                                       | select                                                           | extend                                                            | add / remove                               | focus                                   | clear / back                                                                                                                                                                                 | hide                                                   | menu                                                                                       | edit                                                                              |
| ----------------------------------------------------------------------------- | ------------------------------------------- | ---------------------------------------------------------------- | ----------------------------------------------------------------- | ------------------------------------------ | --------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------ | ------------------------------------------------------------------------------------------ | --------------------------------------------------------------------------------- |
| **an atom or residue in 3D** (Select mode)                                    | lights it on every surface; the hover label | click at the picking level; `selection.set`                      | Shift+click: from the last picked to this one; `selection.extend` | Cmd/Ctrl+click toggles; `selection.toggle` | double-click (its clicks run at once, one history entry); `focus.set` | —                                                                                                                                                                                            | no: hide a component or entity                         | right-click: the atom menu (below)                                                         | no: data is not edited                                                            |
| **an atom or residue in 3D** (Interact mode)                                  | as above                                    | Cmd/Ctrl+click toggles it into the selection; `selection.toggle` | Shift+click; `selection.extend`                                   | Cmd/Ctrl+click                             | click; `focus.set`                      | —                                                                                                                                                                                            | —                                                      | right-click: the atom menu                                                                 | —                                                                                 |
| **empty canvas**                                                              | clears the hover                            | —                                                                | —                                                                 | —                                          | —                                       | a click (a press that moved less than `viewerSpec.interaction.clickSlopPx`) clears the selection in Select mode, with "Selection cleared · Restore"; `selection.clear`, `selection.previous` | —                                                      | right-click: the canvas menu (Reset camera, Back, Select all, Clear selection, Hide legends, Screenshot) | —                                                                                 |
| **a handle** (a cut, a move, the measure tool)                                | lights the handle                           | no: a tool claims the click                                      | —                                                                 | —                                          | —                                       | Escape ends the tool                                                                                                                                                                         | —                                                      | —                                                                                          | drag; one step on release                                                         |
| **a scene row** (structure, component, representation, volume, entity, chain) | lights its atoms                            | click picks it for the inspector (Row clicks, below)             | —                                                                 | —                                          | double-click; `focus.set` with its node | Escape unpicks                                                                                                                                                                               | the eye; `scene.set-visibility`                        | "…" or right-click; Shift+F10                                                              | rename (F2) for components; the inspector                                         |
| **the selection summary** (tab, bar)                                          | lights the selection                        | —                                                                | —                                                                 | —                                          | Focus button; Enter                     | Clear; `selection.clear` (with Restore)                                                                                                                                                      | Hide; `representation.hide` on the selection           | the summary's menu                                                                         | Color (the Selection panel), Show as (the command menu), Hide on the bar; Make a component, measure, clip, move (sections) |
| **a style layer row**                                                         | lights its target                           | click picks it (its value editable inline)                       | —                                                                 | —                                          | double-click                            | —                                                                                                                                                                                            | no: remove it                                          | "…": Select target, Remove                                                                 | its value inline; remove                                                          |
| **a measurement row**                                                         | lights its atoms                            | click picks it                                                   | —                                                                 | —                                          | double-click                            | —                                                                                                                                                                                            | the eye; `measurement.set-visibility`                  | "…": Select points, Remove                                                                 | style inline; remove                                                              |
| **a residue in the sequence band**                                            | lights it in 3D                             | click; `selection.set`                                           | Shift+click or drag: the range; `selection.extend`                | Cmd/Ctrl+click; `selection.toggle`         | double-click                            | Escape clears the selection (with Restore); never the camera                                                                                                                                 | no: hide a track                                       | track menu                                                                                 | no                                                                                |
| **a snapshot row**                                                            | —                                           | click or Enter applies it (viewing)                              | —                                                                 | —                                          | —                                       | —                                                                                                                                                                                            | no: remove it                                          | "…": Retake, Move up/down, Remove                                                          | name, key, description in its editor                                              |
| **a level marker or curve point** (volume)                                    | lights the level                            | click picks it                                                   | —                                                                 | click adds a point; double-click removes   | —                                       | —                                                                                                                                                                                            | —                                                      | —                                                                                          | drag, arrows; one step on release                                                 |
| **a plot cell** (a stage pane: PAE, contact map) | the crosshair; `hover.set` with the pair | click selects the pair; `selection.set` (Restore after) | Shift+click; `selection.extend` | Cmd/Ctrl+click; `selection.toggle` | — | the box's clear; Escape (the pane claims it first) | no | — | drag: a box, `highlight.mark` (never the selection); move, resize |
| **the playback scrubber** (a story's animation, a trajectory's frames; views.md, Playback bar) | its tooltip: the step's title or the frame | a press on the track goes there; `snapshot.seek` | no: one time | — | — | no: Home goes to the start | no: a story without animations has none | — | drag seeks once a frame and stops what plays; ← → a frame, Page Up / Down a tenth, Home / End; viewing, no undo step |

**One gesture, one meaning** (the author's A5, 2026-11-24): Shift+click **extends** (from the last picked to this one),
Cmd/Ctrl+click **toggles** (adds or removes), on every surface and in both modes; Interact mode keeps a plain click for
focus and selects only with a modifier. Nothing a gesture does to the selection is lost for good: clearing it says
"Selection cleared · Restore" (`selection.previous`, a bounded history: `config.selection.historySize`), and the camera
is never reset by a stray click or Escape: `camera.reset` is a command (R, the canvas menu), and `camera.back` steps the
camera history (`config.camera.historySize`).

**Row clicks**: one meaning per row kind.

| Row kind                                                                                                          | Click                                                         | Double-click | Menu ("…", right-click)                    |
| ----------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------- | ------------ | ------------------------------------------ |
| scene node (structure, component, representation, volume, entity, chain, measurement, style layer, extension row) | picks it: the inspector shows it; never changes the selection | focuses it   | its commands, including Select (its atoms) |
| snapshot                                                                                                          | applies it (viewing, not undone)                              | —            | Retake, Move, Remove                       |
| history step                                                                                                      | goes to it                                                    | —            | —                                          |
| selection history entry or named selection (in the Selection summary's menu)                                      | restores or applies it                                        | —            | Forget, Remove                             |

**The atom menu** (right-click on an atom or residue in 3D, both modes; a long press on touch): the hovered target's
label, then Select, Add to selection, Focus, Show surroundings, Color…, Show as…, Measure from here, Make a component,
Copy address; extensions add rows (extensions.md, place "atom menu").

### Edge cases this design renders

The rendering rules for the catalog's command and panel items are section 7 above: EC-1 to EC-8, EC-13, EC-30 to EC-46,
EC-200 to EC-209, EC-222 to EC-227. Their views are drawn in [views.md](views.md)'s Defaults.

## Defaults

The principles have no picture of their own; every view's Defaults in [views.md](views.md) is drawn by them and reviewed
against them: empty, loading, crowded, narrow and dark, each with its mock.

**Mock**: the grammar is played across the built mocks: `Viewer/Selection` (the mock retired) (both modes, extend, toggle, the bar, the
summary's menu, Restore), `Viewer/Sequence` (the band and the canvas on one hover), `Viewer/Scene` (the mock retired) (row clicks, the
inspector), `Viewer/Places` (the stage pane with a stand-in plot: its hover, box and cell click), `Viewer/Command menu` (the mock retired) (families at their group).
**Precedent**: the productivity apps above for the inspector-beside-outline, Blender for handles.

## Configuration

| Item                                                                  | Default                                                             | Why                                                                                             | Alternatives                                        |
| --------------------------------------------------------------------- | ------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------- | --------------------------------------------------- |
| `config.interaction.clickMode`                                        | `interact` (click focuses)                                          | a first click on a structure looks at it; selecting is a decision (with a modifier in Interact) | `select` at start (a host for selection-heavy work) |
| `config.interaction.modes`                                            | `['interact', 'select']`                                            | two modes keep a stray click off the selection; the mode is shown                               | one mode only (the toggle hidden)                   |
| `viewerSpec.rail.hideEmpty`                                           | off                                                                 | a stable rail; empty states say what would fill a tab                                           | on (tabs appear with content)                       |
| `viewerSpec.restoreMs` ([selection.md](selection.md))                  | 8,000 ms                                                            | one restore time for every Restore                                                              | any                                                 |
| `config.interaction.granularity.*` ([interaction.md](interaction.md)) | residue                                                             | what people mean by "this" in a protein                                                         | atom, chain, entity, element, …                     |
| `viewerSpec.interaction.clickSlopPx`                                  | 4 px (10 px on touch)                                               | a press that moved past it was a rotate, not a click: it never clears the selection             | any                                                 |
| `config.selection.historySize` ([selection.md](selection.md))         | 10                                                                  | a lost selection is one Restore away                                                            | any; 0 off                                          |
| `config.camera.historySize` ([canvas.md](canvas.md))                  | 20                                                                  | Reset and stray moves are one Back away                                                         | any                                                 |
| `viewerSpec.hoverLabel.position`                                      | `auto`: the corner on a roomy stage, beside the pointer when narrow | out of the way, near the eye when the stage is small                                            | `corner`, `pointer`, `off`                          |
| `viewerSpec.layout.compactBelowPx` ([views.md](views.md))             | 720 px of the viewer                                                | the shell's                                                                                     | any                                                 |
| `config.history.limit` ([plugin-context.md](plugin-context.md))       | 10                                                                  | checkpoints cost memory on large scenes                                                         | more; with `config.history.maxCheckpointBytes`      |
| `viewerSpec.theme`                                                    | `auto` (system)                                                     | follows the person                                                                              | `light`, `dark`, `high-contrast`                    |
| reduced motion                                                        | the system's                                                        | honored, never overridden                                                                       | —                                                   |
| `viewerSpec.density.rowPx`                                            | 28 desktop, 44 compact                                              | one-line rows; touch targets                                                                    | any                                                 |
| `viewerSpec.targets.minPx`                                            | 24 desktop, 44 compact                                              | WCAG 2.2 AA target size                                                                         | larger                                              |
| `config.reporting.tasks.showAfterMs` ([reporting.md](reporting.md))   | 500 ms                                                              | work past it is a task in the status column with Cancel                                         | any                                                 |

## Rejected alternatives

- **Panels floating over the canvas with a glass look** (a floating right panel and cards over the structure): not
  taken. `@molstar/ui`'s shell docks beside the main area and keeps floating to windows and layers; a floating panel
  hides the structure it edits, and two layout models (floating and docked) doubled the edge cases. Cards (one short
  task in the panel's place) stay: they are the shell's layer.
- **A click on a scene row selects its atoms**: rejected (section 2): picking a row to edit it would lose the selection
  the edit is for.
- **Confirmation dialogs for removals**: rejected (section 4): Undo covers them.
- **One click mode** (always select, focus by double-click): a stray click would change the selection and "look at
  this" would be two clicks; two modes, the mode always on the canvas. A host may still keep one
  (`config.interaction.modes`).
- **Show as in the Selection panel** (a second exception beside Color): the exception stays one; Show as is a family
  like Preset and Styles.

## Consequences

- Every view in [views.md](views.md) has a Defaults with empty, crowded, narrow and dark, and a mock.
- [commands.md](commands.md) gives every gesture in the matrix a command id; the palette, buttons and keys read the same
  definitions.
- `@molstar/ui` has what these rules need or gains it (packages.md): the tree (built), the params form for every
  param type (built) with an editor registry (slice 1), the status line with actions and auto-dismiss as the toast
  host (built); no grouped list (rows and `reorderRows` do).
- The plugin owns `hover`, `selection`, `focus` and `camera` as models; the band, the canvas and every panel bind to
  them, never to each other.

## Tensions

- **Two click modes.** A mode is a hidden state; it is answered by showing it always on the canvas with its picking
  level, and the novice pass times the core tasks in both; `config.interaction.modes` keeps one for a host.
- **Docked panels on a small laptop.** Docking takes canvas width that floating did not; the compact layout and
  collapsing the panel to the rail answer it; measured at the novice pass on a 1280 × 800 screen.
- **The state tree panel's words.** It shows cells and transforms (section 11's exception); carried as an expert panel,
  off in the default composition's rail until asked.

## Self-check

The claim: one model per shared state (hover, selection, focus) and one grammar make every surface agree. Negated:
surfaces with their own selection (a band that selects residues the canvas does not show). The negated world explains
the cases where a surface cannot show what is selected (a structure's band not followed, a hidden component): the
selection still holds there and the surface says "selection not shown here" instead of dropping it, a cell of the matrix
to fill per surface. Built: none; planned with the first slice that draws.

## In the specs

| Decision                                         | Where                  |
| ------------------------------------------------ | ---------------------- |
| shared hover, selection, focus models            | plugin/commands › Models        |
| everything a command; results in words           | plugin/commands › Commands      |
| the interaction matrix                           | viewer › Interaction   |
| custom command UI and row rules                  | viewer › Views         |
| keyboard, compact, themes, accessibility targets | viewer/panels › Accessibility |
