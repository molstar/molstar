# Mol\* UI shell: the specification

`@molstar/ui/shell` (`packages/ui/src/shell/`): a generic app shell. The app gives it a main view and views; the shell
docks them around the main area, floats them as windows, or shows them in a layer over it. This spec is the behaviour
and its reasons; how a view's content is laid out is the foundations' (`styles §8`). Code comments cite its sections
(`shell §2`). The code is the truth for how.

| File                                  | What                                                                                                                                                                                                   |
| ------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `layout.ts`                           | the layout's public names, re-exported from the files below (§2)                                                                                                                                       |
| `layout-types.ts`                     | `ShellLayout`, its nodes, `Rect`, the sizes and `defaultLayout` (§2)                                                                                                                                   |
| `layout-tree.ts`                      | pure helpers on nodes: `containsLeaf`, `stacked0`, `isGridShape` (§2)                                                                                                                                  |
| `layout-index.ts`                     | `layoutIndex` and the lookups on it (`findView`, `mainNode`, `nodeOf` …) (§2)                                                                                                                          |
| `layout-normalize.ts`                 | `normalize`: the invariants every operation ends with (§2)                                                                                                                                             |
| `layout-ops.ts`                       | the operations: `moveView`, `moveToEdge`, `removeView`, `resizeNode`, `arrangeGrid` … (§2, §2.1)                                                                                                       |
| `layout-edges.ts`                     | the edge containers: `edgeNodes`, `edgeOf`, `homeOf`, `splitsOutside`, `hoistEdges`, `withEdge` (§2)                                                                                                   |
| `layout-move.ts`                      | `moveTarget`, `moveGroup`: one checked operation for every move (§2)                                                                                                                                   |
| `move-rules.ts`                       | `ViewMoves`, `MoveRules`, `Refusal`, `moveRefusal`: what a move may do (§2)                                                                                                                            |
| `folds.ts`                            | `foldPlace`, `isFolded`, `foldGroup`, `unfoldGroup`, `restGroup`, `wakeGroup`: what a fold folds, the fold operations (§2)                                                                             |
| `layout-persist.ts`                   | `validateLayout`: a stored layout back (§2)                                                                                                                                                            |
| `layout-geometry.ts`                  | `clampRect`, `cornerRect`, `freeCorner`, `placeWindow`: window geometry (§2)                                                                                                                           |
| `keep.ts`                             | `keepLayout`: the keeper, a debounced save to the app's store (§2, Persistence)                                                                                                                        |
| `give-way.ts`                         | `giveWay`: a group whose active view went absent shows the one before it (§2, Visible flags)                                                                                                           |
| `contributions.ts`                    | `ordered`, `overridden`: an id list with a rest marker, overrides by id (§2, Contributions)                                                                                                            |
| `shell-model.ts`                      | `ShellModel`: the layout, navigation, persistence, composing the collaborators below (§2)                                                                                                              |
| `shell-moves.ts`                      | `ShellMoves`, `dockTarget`: the moves, the close rule, a view shown (§2)                                                                                                                               |
| `person-acts.ts`                      | `PersonActs`: the chosen views, the lock, the rules by who does an operation, the layout's undo and its steps (§2)                                                                                     |
| `shell-types.ts`                      | the model's types (`ShellViewDef`, `PanePort`, `ShowOptions` …), `viewRef`, `viewIdOf`, `keyOf` (§2, §2.1)                                                                                             |
| `shell-labels.ts`                     | `ShellLabels`, `DefaultShellLabels` (§6)                                                                                                                                                               |
| `view-registry.ts`                    | `ViewRegistry`: views, sections, rail items, which are absent (§2)                                                                                                                                     |
| `view-placement.ts`                   | `placeMissing`, `placeAtHome`, `newWindowRect`: where a view goes (§2, §2.1)                                                                                                                           |
| `region-sizes.ts`                     | pure functions on a layout: the region's and the docked sizes kept within the area, windows fitted, panes followed (§2.1, §3.3)                                                                        |
| `region-sizing.ts`                    | `RegionSizing`: resize, fit, the grid, the sizes a narrower shell took, the crowded rule's place (§2.1, §3.3)                                                                                          |
| `crowded.ts`                          | `CrowdedRule`, `eachColumn`, `leastWidth`: the columns beside the main area and the side column that folds when they crowd it (§3.3)                                                                   |
| `free-rect.ts`                        | `FreeRect`, `overInsets`, `freeRectOf`, `EdgeWidth`: the free rectangle, from the main area's size, the layout and the bands (§2.1, Docking)                                                           |
| `pane-state.ts`                       | `PaneState`: a pane's status, port, title and insets; active, hovered, focused, maximized (§2.1)                                                                                                       |
| `shell-chrome.ts`                     | `ShellChrome`: the card, page and modal; expanded, fullscreen, the width, the area, the mode (§3.6, §3.9)                                                                                              |
| `shell-presentation.ts`               | `ShellPresentation`: the base of `ShellModel` reading its chrome (the layers, Back, Expand, Fullscreen, the sizes, the mode)                                                                           |
| `shell-region.ts`                     | `ShellRegion`: the base of `ShellModel` over the main area's panes and the docked sizes (maximize, the active pane, a pane's status, port, title and insets, fit, resize, the grid, the widths) (§2.1) |
| `view-state.ts`                       | `ViewState`: a view's subject and section focus (§2)                                                                                                                                                   |
| `rail.ts`                             | `RailSteps`, `railEntries`, `fitRail`, `railHideIcon`: the rail's order, steps, More and Hide icon (§3.2)                                                                                              |
| `pane-label.tsx`                      | `PaneLabel`: a pane's label over its stage (§2.1)                                                                                                                                                      |
| `view-menu.ts`                        | `viewMenu`, `paneMenu`, `railMenu`: the layout menus (§2, §2.1, §3)                                                                                                                                    |
| `move-to.ts`                          | `moveToMenu`, `movePlaces`, `moveToZone`, `MoveToHost`: Move to ›, from the drag's zones (§3.10, §4)                                                                                                   |
| `pane-map.ts`                         | `PaneMap<T>`: what the app keeps a pane; `PaneLinks`: panes the app keeps in step; app side (§2.1)                                                                                                     |
| `placements.ts`                       | `StagePlacements`, `motionOf`, `sideOf`, `overRung`: views placed on the stage, `place` (§2.1, Placements)                                                                                             |
| `placement-items.ts`                  | `placementRows`, `placementItem`, `paneToggle`: the placements as menu rows and toolbar items (§2.1, Placements)                                                                                       |
| `view-handle.ts`                      | `viewHandle`, `ViewHandleAttr`: an element the app draws as a view's handle (§2.1, A view's handle)                                                                                                    |
| `handle-menu.ts`                      | `handleMenus`: a handle's press opens its view's places, in every layout (§2.1, A view's handle)                                                                                                       |
| `bands.ts`                            | `ShellBands` (`shell.bands`), `bandGeometry`, `bandCap`: the bands' geometry, size, mode, order and folds (§2.1, Bands)                                                                                |
| `band-view.tsx`                       | `BandsLayer`, `bandMenu`, `followBands`: the bands drawn, their resize bar, end, menu and folded stack (§2.1, Bands)                                                                                   |
| `view-frame.tsx`                      | `ViewFrame`, `ViewHost`, `lazyView`, `viewBody`, the view primitives (`ViewStack` … `ViewHeading`, `styles §8`)                                                                                        |
| `section-list.tsx`                    | `SectionList`: a slot's sections as `Expandable`s (§2)                                                                                                                                                 |
| `card-width.ts`                       | a card's width: the column's, or its own (§3.6)                                                                                                                                                        |
| `shell-view.tsx`                      | `ShellView`: the root, `Desktop`, F6 (§3)                                                                                                                                                              |
| `docking-view.ts`                     | `overMain`, `followFree`, `focusOnPress`: the main area under the parts in `over`, its insets, the press's focus (§2.1, Docking)                                                                       |
| `view-bodies.ts`                      | `ViewBodies`: each view's body, kept while it moves (§3.1)                                                                                                                                             |
| `view-helpers.ts`                     | the shown views of a group, the `same*` comparers, `holds`, `menuRoot`, `anchorIn` (§3)                                                                                                                |
| `dock-tree.tsx`                       | `DockTree`, `Splitter`, `GroupView`, `PaneGroupView`, `Tabs`: the trees (§2.1, §3.3)                                                                                                                   |
| `region-view.tsx`                     | `Region`, `MaximizedHost`, `OverHost`, `followPlacements`: the main area's region, the placed views (§2.1)                                                                                             |
| `rail-view.tsx`                       | `Rail`, `MainCorner`, `RailToggle` (§3.2)                                                                                                                                                              |
| `folds-view.tsx`                      | `LeftEdge`, `BottomFoldButton`, `BottomHandle`: what a folded edge container draws (§3.3)                                                                                                              |
| `badge.tsx`                           | `Badge`, `badgedName`: a view's badge and its name read with it (§2, §3.2); `changedProps`, `changedName` (§3.2)                                                                                       |
| `changed-views.ts`                    | `ChangedViews`: the views changed out of sight, `markChanged`'s (§3.2)                                                                                                                                 |
| `windows-view.tsx`                    | `WindowsLayer`, `WindowView` (§3.4)                                                                                                                                                                    |
| `dock-targets.ts`                     | `dockTargets`, `hitZone`: the zones a drag offers, pure (§3.10)                                                                                                                                        |
| `dock-clear.ts`                       | `clearGuides`, `clearShift`: the guides moved off the stage's chrome, pure (§3.10)                                                                                                                     |
| `dock-source.ts`                      | `dockSource`, `viewsOf`: what a press drags, read before the slop (the shell view's chunk, §3.10)                                                                                                      |
| `dock-load.ts`                        | `dockLoader`: the one `import()` of the drag's chunk, from the first press or Move to's first read (§3.10)                                                                                             |
| `dock-read.ts`                        | `dockBoxes`, `dockPlaces`: the boxes read at a drag's start, the zones made (the drag's chunk, §3.10)                                                                                                  |
| `dock-overlay.ts`                     | `DockOverlay`: the outlines, guides, preview, pill and ghost (§3.10)                                                                                                                                   |
| `dock-folds.ts`                       | `DockFolds`: a folded part unfolded under a drag (§3.10)                                                                                                                                               |
| `dock-drag.tsx`                       | `DockDrag`: the press (slop, long press, locked and fixed), its one listener, the swallowed click (§3.10)                                                                                              |
| `dock-session.tsx`                    | `createDockSession`: the drag itself, the overlay it makes, the drop, Move to's read (the drag's chunk, §3.10)                                                                                         |
| `layer-hosts.tsx`                     | `CardHost`, `PageHost`, `ModalHost` (§3.6), `KeptFrame` (§3.1, on `Kept`)                                                                                                                              |
| `shell-overlays.tsx`                  | `BusyOverlay`, `FileDrop` (§3.6)                                                                                                                                                                       |
| `compact-view.tsx`                    | `Compact`: the compact layout (§3.7)                                                                                                                                                                   |
| `shell.module.css`, `view.module.css` | the shell's sizes and the view frame (`styles §8`)                                                                                                                                                     |
| `dock.module.css`                     | the drag's overlay (§3.10; loaded with the drag's chunk; the sources' `touch-action` and the status are `shell.module.css`)                                                                            |

## 1. Principles

- **App-independent.** The shell knows views, groups, windows, cards and pages, not a domain's things. The main area is
  the app's (a canvas, a document, a chart); nothing in the shell reads a plugin, a canvas or a command manager. Why:
  one shell for every Mol\* app, and apps of other domains.
- **One docking model.** Every panel is a _view_ in a _group_; a group is docked in a split tree around the main area or
  floats as a _window_. Docks, pinned and floating panels, and dialogs are all cases of it (§2). Why: one set of
  operations (show, move, float, dock, close), one stored value.
- **Docked is beside the main area, or over its margins** (`ShellOptions.docking`, §2.1 Docking). `beside` (default): a
  docked group takes its width; the main area ends where it begins. `over`: the main area fills the shell's box and the
  docked groups are opaque surfaces over its margins; the layout, its operations, save and restore are the same. Nothing
  floats over the main area except windows (and the layers: card, page, modal, busy). Inside the main area, the same
  model docks views beside the app's content (§2.1). Why: a panel floating over the content hides what it is about; a
  docked part over a canvas's margin keeps the canvas's size as it opens. A panel floating over the main area, chrome
  tinted by the main area's content, and a splash are not part of this shell.
- **The app's Home** (its view at the rail's head, `place: 'head'`) gives the rail's toggle in the main area's corner
  its mark (§3.2): the button that brings the rail back shows the app's own icon; the Mol\* star (`molstar` icon) only
  for an app with no Home. Why: the toggle is how a person gets back to that app's controls, so it shows that app.
- **Hidden UI does no work**: a view body no frame shows is paused (`dom §1`, activity), and so is a group that does not
  show (a folded rail group, the right column while the rail is hidden, a folded tab group's body); the rest of the
  shell under a modal is `inert`.
- **The app keeps what is the app's** (§5): the main area's toolbar, the status, the log, storage, commands.

## 2. The model

`ShellModel` (`shell-model.ts`), DOM-free; the layout is a value (`ShellLayout`, `layout-types.ts`) and every operation
is a pure function on it ending in `normalize`, so the model only ever holds a valid layout.

- **A view** (`ShellViewDef`): `id`, `title` (its name: the rail's tooltip, a tab's label, its header), `heading?`
  (shorter text or a view for its header), `kind?` (a muted word after the title, what the view shows now:
  `styles §8.3`), `icon`, `render` (a `ViewRenderer`: this runtime's, a custom element, React's), `actions?` (rendered
  in its header), `order?` (among its group's views, across contributors; a number or a state: Contributions by state),
  `place?` (`head` | `strip` | `foot` on the rail), `visible?` (a reactive flag), `priority?` (More, §3.2),
  `compactBar?`, `size?` (as a window; default `DefaultWindowSize`, 360 × 320), `minSize?` (of every window holding it),
  `home?`, `region?` (§2.1), `placements?` (§2.1, Placements), `canvas?` (§2.1), `instances?`, `remember?`,
  `persistent?` (a card that stays on a press outside), `onDemand?` (a docked view hidden until asked for: hidden views,
  below), `fill?` (the content fills the body and scrolls its own parts). `registerViews` returns its undo (an extension
  unloads); an unregistered view keeps its place in the layout (it lands there when registered again), leaves any layer
  it was open in and is `absent` (Contributions that come and go). A view registered again under its id replaces the one
  before (its `visible` flag followed instead, a new rail button); the undo of the one before then does nothing. Why: an
  extension reloads.
- **Sections** (`ShellSection`: `slot`, `title`, `heading?`, `order`, `when?`, `whenChanged?`, `open?`, `count?`,
  `render`): what extensions add to another view's slot instead of a view of their own (`registerSections`). A section
  shows while its `when` holds, asked again as the view's subject changes and as its `whenChanged` does (a value fetched
  for the subject). `SectionList` shows a slot's sections as `Expandable`s by order, each open as the person left it
  this session (`sectionOpen`), else open, or folded under `collapsed` unless its own `open`. `show(id, { section })`
  opens that section and scrolls it into view (`ctx.focus`, a new value at each such `show`). **Sections that count**:
  `count` is how many rows a section draws now; `SectionList`'s `empty` (the app's words) shows as one line, the
  sections kept mounted but out of sight (a section may need its view to count its rows), when every section that shows
  says 0 (one without `count` counts as drawing; no section shown at all is every one saying 0). Why: one view
  collecting other owners' rows needs one empty line, not one per owner.
- **Lazy views** (`lazyView(load, { what, labels? })`, `view-frame.tsx`): a `ViewRenderer` whose `load` is asked at its
  first mount (the first show), once: what it gave is kept, so a second mount does not load. A failed load draws one
  line in the view, `ShellLabels.loadFailed(what)`, with a button (`retry`) that asks again, and nothing else breaks;
  disposed before the load ends, nothing is mounted. Why: every app wrote its own lazy view.
- **Contributions** (`ordered`, `overridden`, `contributions.ts`): what an app does to parts others contribute (views,
  rail items, sections, toolbar items; anything with an `id`). `ordered(entries, order, { rest })` puts the listed ids
  first in the list's order, the marker (`...`) standing for the others in their own order (the others last when the
  list has no marker); an unknown id, an id listed twice or a second marker is refused with a reason (`{ refused }`,
  else `{ entries }`). `overridden(entries, overrides)`: `null` removes an entry, an object patches it, its id kept; an
  id that is no entry is ignored, not refused (the entry may register later). `@molstar/core` has no id-list ordering
  with a rest marker (`data/util/` checked).
- **Rail items** (`RailItem`: `run?(anchor)`, `menu?()`, `group?`, `order?`, `priority?`, `caption?`, `pressed?`,
  `visible?`): app-wide tools on the rail that are no view (the theme, the command menu); `registerRailItems` returns
  its undo. An item with a `menu` and no `run` opens it on a press, beside the button (`openMenuBeside`: its top at the
  button's, its bottom where it would leave the window), read anew each time (a choice marks the chosen row with
  `checked`). Never on hover: the pointer travels along the rail to other buttons, the hover is the tooltip's, and touch
  has none.
- **The app's own settings are at the bottom**: the theme (and the like: what changes the app, not the work) is an item
  with no `group`, so it sits in the rail's foot, under the foot views. **The command menu is in the corner**: an item
  with `corner`, the rail's last button, under its Hide button (the shell's bottom-right corner; it stays when the rail
  runs short). Why: one place in every app built on the shell, found without looking; the top of the rail is for the
  work.
- **A group** (`GroupNode`): views shown one at a time, its `active` one, `fold` (only its strip shows, and who folded
  it: `{ by: 'person' }`, the person's, unfolded by their explicit act or a show; `{ by: 'part' }`, its part's: it had
  nothing to show (`rest`), or is the right group placed before anything opened it: the rail shows its buttons; the
  default layout folds nothing at the left and the bottom, made open), a `size` in px along its parent split. Its strip
  is the rail (§3.2) or a row of labelled tabs (§3.3). Why `by`: a part that wakes must not unfold what the person
  folded under their hand.
- **Folds** (`folds.ts`, pure; the model's methods write them): what a fold folds is read from where the group is
  (`foldPlace`), so a moved group folds as its new place does: the **head** of an edge container (its first group toward
  the shell's edge; the right one the rail's group) folds the container whole, its other groups folded with it
  (`isFolded`); a side column with nothing open (its head of only hidden views over a folded lower group) is folded
  whole too, drawn as its edge (`columnFolded`); a lower group in a side column folds to its header. **Only a group with
  a fold place folds** (`fold-place.ts`): a group outside the edge containers (a custom home beside the main area), a
  bottom group beside the bottom's head, the region's groups and windows do not; `fold` and `setFold` leave them as they
  are and `normalize` takes a fold off them (a stored layout too). Why: such a fold left a sliver nothing named. A group
  that folds always leaves its edge, the rail, its header or its button (§3.3). `fold(group)`, the person's, from open
  only; `unfold(group, ref?)`, whoever folded it, its column too when it is under a folded head, `ref` then shown in it;
  `toggleFold(group)`; `rest(group)`, the part's (an open group folds `by: 'part'`); `wake(group)` unfolds only what its
  part folded; `reveal(ref)`, an action needs the view: it is `show` (back if hidden, its group and column unfolded
  whoever folded them, active, a window raised). A move by the person is an explicit act: the group and column it lands
  in unfold (`MoveRules.person`); an app's move keeps the fold, the view getting its button there. Each takes
  `ActOptions` (a fold is a step of the person's undo, not refused while locked: visibility). Why rest and wake apart
  from fold: a part that unfolds itself under the person's hand moves the layout without a gesture of theirs.
- **Badges** (`ShellViewDef.badge?: ReadonlyState<number | string | undefined>`): a count or a short mark on the view's
  tab, its rail button and its edge button (§3.2, §3.3), summed on the folded bottom group's button (a mark counts 1);
  undefined, empty or 0 shows none; a number is read with the title in the button's name (`labels.badged`: "Issues, 3").
  Why a field: a count parsed from a title breaks on translated titles.
- **The layout** (`ShellLayout`, versioned): `root`, a tree whose leaves are groups and the one main area and whose
  inner nodes are splits (`row` | `column`, `size` in px; the node holding the main area takes the rest); `windows` (a
  group, a `rect` relative to the main area, a stacking `z`); `hidden` (views out of view by choice); `rail` (whether
  the rail and the docked column show); `seq`. Default: the main area alone; the right group is made beside it, 340 px
  wide (`DefaultColumnSize`, `ShellOptions.sizes.right`), as the first view is placed there.
- **One tree, its edge containers outermost** (`layout-edges.ts`): `row(left?, column(row(…main…), bottom?), right?)`.
  The **left** and the **right** containers are the root row's first and last children that do not hold the main area (a
  column of groups at the shell's edge; the right one the rail's column), the **bottom** the last child of the column
  holding the main area (a group under it, between the columns, not under them). Found by their place, never by an id
  (`edgeNodes`, `edgeOf`, `homeOf`), and their places are theirs: nothing is placed outside them (`splitsOutside`: a
  split of the root row at its left or right, or of an edge container along the line it lies in, is `nowhere`; a split
  across one stays inside it, its size kept), so the node at an edge's place is always that edge's. Why: one tree keeps
  one set of operations, sizes, save and restore (separate edge lists would need their own); a split that joined the
  root row would take the rail's column over, the old one dropping inward with its width lost.
- **Invariants** (`normalize`, after every operation): exactly one main area, in the tree (put back at the left when
  missing); no empty group (one holding only hidden views stays: a hidden place, to come back to); the edge containers
  outermost (`hoistEdges`: a root column whose row around the main area has outer parts becomes a root row of those
  parts around it, so a group split off under the whole row lands between the columns; an empty container goes); no
  split with fewer than two children (the only child takes its place and its size); no split directly in a split of its
  direction (its children join the parent); every child but the one taking the rest has a size of at least its level's
  least (default `DefaultGroupSize`, 280): a docked width `MinGroupSize` (180), a height (a column's children, the
  bottom group) and a pane of the region `MinPaneSize` (64: a header and a row); a group's `active` one of its views
  that is not hidden; each view in one place; window rectangles at least `MinWindow` (240 × 160), windows renumbered by
  stacking order; ids unique. Why: the view renders any tree it is given; every rule it relies on is checked once, here.
  A stored size is clamped here too, by its level (`validateLayout` reads it as stored): a pane's least is not a docked
  group's. A node that needs no change is kept (the same object), and so is every node above it whose children are kept;
  operations (`mapTree`) rebuild only the path to what they change. Why: a drag writes a layout a frame; readers compare
  nodes by identity (a window's move leaves the trees, the region's panes and their status untouched).
- **The index** (`layoutIndex`): what readers ask of a layout value (a node, its parent, a view's or a group's place,
  the rail group, the right column, the region, a group's column), built at the first ask and kept with the value
  (immutable). `findView`, `findGroup`, `inRegion`, `railGroup`, `columnOf`, `gridPeers`, `viewOpen` (on screen: placed,
  not hidden, its group's open view, its column shown) … read it. Why: a drag writes a layout a frame, and every tree
  node, group, splitter and port asked again by walking it.
- **Instances**: a view is `single` (default: one place; `show` brings it where it is) or `many`: each instance is a ref
  `id#key` (`viewRef`, `viewIdOf`), its own place, size, `subject` and section focus, opened by
  `show(id, { key, subject })` (key `default` when none) and gone on close. Instances are not placed at registration;
  the layout keeps their keys and the app maps them back to subjects, or drops them.
- **Homes** (`home`): a group id (default `right`): placed there at registration by `order` (unless the layout has it: a
  stored layout keeps where the person put it); a group that is not there is made: `left`, `right` and `bottom` at their
  side of the shell (an edge container, a new group in it when it is there; the bottom one joined), at
  `ShellOptions.sizes` (left and right `DefaultColumnSize` 340, bottom `DefaultBottomSize` 180, any px down to
  `MinPaneSize`; clamped as any docked size, so the main area keeps `MinMainSize`), any other beside the main area, on
  its right. `float`: a window, at `show`. `stage`, `band`: the main area's region, at `show` (§2.1). `card`, `page`,
  `modal`: a layer (§3), not in the layout. `show`'s `target` places it elsewhere for this once. Placing is not opening:
  a group keeps showing what it showed, folded or not. **A view registered after mount** goes to its home the same way
  and changes nothing else: the group's active view stays, a folded group stays folded (its edge, the rail or its button
  gains the view), a home not there is made at its side with the late view its active one (open at the left and the
  bottom; the right group folded by its part until shown). Why: a view a part registers when its content first exists
  must not take the screen from what the person looks at.
- **Operations** (`ShellModel`, named for what a person does):
  `show(id, { key, subject, section, anchor, anchorRect, target })` (a layer opens; a placed view becomes its group's
  active one, the group opens, a window raises, a hidden view comes back, a rail group's view shows the rail; an
  unplaced one goes home; a docked `show` closes the card); `select(ref)` (a press on a strip button: shows it, or folds
  its group when it is the open one of a group docked beside the main area; a pane's tab and a window's never fold: a
  pane has no strip to fold to); `fold`, `unfold`, `toggleFold`, `rest`, `wake`, `reveal` (Folds, above);
  `move(ref, target)`, `moveGroup(group, target)` (below); `float(ref, anchorRect?)`; `dock(ref, into?)` (into a docked
  group, default its home; Dock right is `RightGroup`); `merge(from, into)` (a window's views into another group);
  `splitBelow(ref)` (a new group of `DefaultSplitSize`, 240 px, under its own, when its group has another view);
  `moveInColumn(ref, ±1)`; `close(ref)`; `resize(node, px)`; `setWindowRect`; `raise`; `toggleRail(shown?)`;
  `resetLayout`; `resetLocation(ref)`; `applyLayout(id)`; `undoLayout`. A group left empty goes; a split left with one
  child collapses. Each layout operation takes `ActOptions` last (`{ by: 'person' }`; left out, the app's): who does it,
  said by its caller (below, Whose moves the locks govern).
- **One operation for every move** (`moveTarget(layout, ref, target, rules)`, `layout-move.ts`): a `DockTarget`, the one
  way a view changes place: `tab` (a group's tabs at an index, default the end), `split` (a new group beside a node: a
  group, the main area, the content, a split; on a side), `edge` (into an edge container at an index: a new group in a
  column, the bottom group joined; the container made at its side when not there), `region` (beside the content),
  `float` (a window at a rect); each may give the new group's `size`. Pure, ending in `normalize`, or a `Refusal` with
  its reason's key: `layoutLocked`, `cannotMove` and `standsAlone` (the rules, below; `ref` the view titled),
  `cannotRemove` (a `close` only), `nowhere` (no such group or node, or a split outside the edge containers),
  `unchanged` (onto its own place, whether or not it showed there: the layouts compared by shape, ids aside). A group a
  move makes keeps the id of the group its view leaves when that was its one view and it lands in the same edge
  container. Why: the edges' well-known ids (`right`, `left`) stay, so a later view at that home joins its group rather
  than making a second one. `moveGroup(layout, group, target, rules)`: every view of a group in order, its active view
  kept, its hidden ones hidden, refused onto itself. The model's `move` and `moveGroup` write it through the one layout
  write and answer the refusal; `dock`, `float`, `split`, `merge`, `splitBelow`, `moveInColumn` build a target and go
  through it (`dock` into a group that is not there makes it, with its id, `placeAtHome`); `show`'s `target` is a move
  too (refused, the view shows where it is or at home). A band (§2.1, Bands) is a target too (`{ kind: 'band', edge }`),
  checked as a move into the region. Why: a drag, a menu row, a command and an app's call end in one checked operation
  on one value.
- **Chosen views and locks** (`move-rules.ts`, `person-acts.ts`): `ShellOptions.moves` (`chosen`, the default: a view
  moves by the person only when it opts in; `all`: every view); `ShellViewDef.moves` (`true`, or an object that opts in
  too and says where the view may not go: `float`, `region`, `docked` false; `join: false`, it stands alone: never
  shares a group, neither joining one nor taken in, the bottom edge onto a group included; `homes`, the edge containers
  it may be docked in); `ShellOptions.locked`, `ShellModel.locked` (a settable state: the layout fixed for the person).
  `mayMove(ref, ignoreLock?)`: the person may move it (not locked unless `ignoreLock`, chosen). **Whose moves they
  govern**: `chosen` and `locked` the person's operations only, and each operation says whose it is: `{ by: 'person' }`
  from every control (a menu row, a frame's, a pane's or a window's ✕, a view's own `ctx.close`, a rail or tab press,
  the rail's overflow and its show and hide, a splitter, a window's title and grips, a command the person runs); left
  out, the app's. No mode: an app's call made while a person's gesture is held or from inside a person's act is the
  app's. So an app's own command that splits its canvas works on a view the person cannot move; a view's `moves` object
  holds for every move, the app's too. The lock also refuses the person's resizes (a splitter, a fit), a window's drag,
  the grid and a reset; showing, closing, folding and the rail stay the person's. A target a view may not take is never
  offered (the menus run `moveTarget` per row). Why the default: an app's frame is its own design; the few views a
  person arranges opt in. Why no mode: a mode read from the model leaks into whatever runs while it is set (an app's
  move refused, or taken into the person's undo step).
- **Undo** (`undoLayout()`, `canUndoLayout`, `view.undo-layout`): the last `layoutUndoDepth` (default 20, 0 none) layout
  values the person's acts wrote, each operation `by: 'person'` one step (a move, a close, a fold, a put back, a
  resize), and a gesture over time one step at its end (`layoutStep()`, its commit: a splitter's or a window's drag, a ✕
  that closes a group's views; an operation inside an open step is part of it; it changes no rules), kept as `save`
  keeps them (the person's sizes); the app's own calls are no steps, nor a press that only shows a view in an open group
  (a press that unfolds, on a rail button, an edge, the bottom's button or a header, is a step alike), nor an undo
  itself, nor a write of the same value; a `restore` from outside clears them; a locked layout refuses. An undone value
  is written as a `restore` writes one (the views registered since at their homes, folds that cannot fold opened, sizes
  clamped), the steps kept. It is value undo: the whole layout goes back to the step's, so an app's own write made after
  the step (a move, a view placed) goes back with it. Why: a drop in the wrong place is one key back, without the app's
  document undo (a layout is not the document); values, not inverse operations, so a step never fails to apply.
- **Close** (`close`, the one way out; the menus' Hide is it; docking L2's one close rule): a layer's view leaves its
  layer; a placed view is hidden where it is, its place kept: in any group (the rail's too: ✕ never folds), an edge
  container, the region, a window; a group holding only hidden views stays (a hidden place: its node draws nothing, a
  window none of whose views shows is hidden, a pane of only hidden views is no pane: a maximize ends, the active pane
  falls back to the content). `show` (Put back) returns it there. **A view the person cannot remove**
  (`removable: false`): the person's `close` (a ✕, a menu row, `ctx.close`, `view.close-pane`) is refused, `close`
  returns `{ refused: 'cannotRemove', ref }` and nothing changes; the app's own `close` hides it as any, and a layer's
  view (card, page, modal) is no placed view: its ✕ stays. Why: a view the app cannot do without (Struct\*'s Home) must
  not leave by a stray click, while the app still decides; the rule is `PersonActs.closeRefusal`, with the moves'
  (`person-acts.ts`). A view moved by the person has its new place as its home: its place in the layout is it. An
  instance, and a view whose home places it at `show` (`float`, `stage`, `band`), leave the layout (shown again, at
  their home: the app placed them); a `band` view in its band is hidden there instead (its edge, mode and kept size kept
  for Put back; with `remember: false` it leaves); an on-demand view keeps its rule (below). Why: a view closed in one
  place came back and in another was lost for good.
- **Every layout write** (`#setLayout`, one place) keeps what refers to the layout true in the same batch: the windows
  fitted (each at least its views' `minSize`, inside the main area); the maximize and the active pane (§2.1); what was
  kept for a ref that left the layout and every layer goes (its port's states, its own title, its subject and section
  focus): a port an app still holds keeps working, a new one is made on demand.
- **Visible flags** (`visible`): while false the view is `absent`: it leaves its strip and the rail, keeps its place,
  and comes back there. `shows(ref)` is registered, not absent, not hidden. **A conditional view gives way**
  (`giveWay`): when the active view of a group is absent, the group shows the view it showed before it that is still
  there (not absent, not hidden: a short history per group, 8 views, kept for the session), else its first such view; a
  folded group stays folded, a group with none left is as it is. Followed on every layout write and every flag change.
- **Contributions by state**: `order` may be a `ReadonlyState`, as `visible` is (`orderOf` reads it now; a number or a
  state only, no other stream: the model follows a state without a subscription a view): a change moves the view's tab
  and rail button among its group's views (`reordered`, one layout write) and nothing else: the group's active view, its
  fold and its size stay; a band (a group of one) does not move. A view whose `visible` turns false comes back at its
  place, its fold, its size (a band's kept size) and its body (its scroll: the body is kept while it is absent) kept.
  Why: parts that come and go with what is open come back in the same slot.
- **Contributions that come and go**: every contribution point takes a registration that returns its undo, one shape
  (`register…(entries): () => void`): views (`registerViews`; a band is a view placed along an edge), rail items
  (`registerRailItems`), sections (`registerSections`). A module that registers nothing draws nothing (never a greyed
  control); its undo takes what it added away: an unregistered view leaves as a view whose `visible` turns false (it is
  `absent`: its group shows the one before it, `giveWay`; a band takes no room), its place kept for when it registers
  again. Why: a module adds its controls only when it loads.
- **Hidden views** (`hiddenViews`; `layout.hidden`): a placed view closed: out of view by the person's choice, without
  unregistering; its place kept; part of the layout, so a stored one keeps it hidden. `show` brings it back: asked for
  by name, it shows. **On demand** (`onDemand`): a docked view that starts hidden (a story, a plot, a form opened from
  another view): placed at its home hidden at registration, restore and reset, left out of `save()` (a restore never
  opens it); `show` docks it in its group as any view (resizable, one at a time, its strip button while not hidden),
  another view shown over it keeps it there; `close` (its ✕, not a fold) hides it and its group shows the view it was
  shown over again while that one shows there (`#over`, kept for the session), else folds. The rail's menu offers no
  Show for it. Why: a panel opened from another (Settings over a plot, a note's editor over a list of notes) docked as a
  card layer could not be resized, hid the panel under it, and closed when another panel opened.
- **Window geometry** (`layout-geometry.ts`, `view-placement.ts`): a new window opens at its last rectangle this session
  (`remember` not false), else beside `anchorRect` (to its left, top level with it, 8 px apart; without room, below it),
  else cascaded from the main area's top-left (16 px in, 24 px a step); embedded, at 0.8 of its size; at least its
  `minSize`. Every layout write fits every window (`#fitWindows`): at least its views' `minSize`, then clamped
  (`clampRect`): no larger than the main area and inside it (the area wins over `minSize`). Before the main area is
  measured (headless), windows are placed in `UnmeasuredArea` (1200 × 800). Why: a window's header stays reachable
  however the shell shrinks. `cornerRect(area, size, corner, inset)` places one at a corner of the main area, `inset` px
  in (a plot floated at the stage's top right), clamped the same; the app keeps a person's box per pane if it wants it
  (§5). **A place kept** (`ShellLayout.places`: ref → `Rect`, relative to the main area): `save()` writes each view's
  last rectangle (the open windows', the session's last ones) unless its `remember` is false; a stored layout's places
  are read back like the session's last rectangles (`newWindowRect`: this session's, else the layout's, else below), and
  a reset forgets them. A layout holds `places` only once a window was placed. A stored entry that is no rectangle is
  dropped (the layout and the other entries are kept). **A free corner**
  (`freeCorner(area, size, occupied, { inset, top })`): the first corner of the main area, top right, top left, bottom
  left, bottom right, that no rectangle of `occupied` overlaps, the top corners under `top` px (a band) and `inset` px
  in (default `WindowMargin`); undefined when all four are taken. `ShellOptions.windowCorners` (`occupied()`, `inset`,
  `top`) makes a new window with no kept place and no anchor use it, else it cascades. Why: an app with parts over its
  content opened windows under them.
- **Persistence**: the app stores the layout; the shell never touches storage. `save()` hands the value out (views with
  `remember: false` taken out, so they open at their home and default size each session); `restore(value)` takes one
  back: validated field by field (`validateLayout`: another version, or any field of a wrong shape or missing, is
  refused and the current layout stays, a `ShellOptions.layout` refused starts from the default; nothing is filled in,
  there is no other shape to migrate: `LayoutVersion` 2 holds the fold's `by`, a version-1 value is refused), windows
  fitted, registered views it lacks placed at their homes, unknown refs kept (a view registering later lands where it
  was left). `ShellOptions.layout` starts from a stored one. Why: whether a session remembers the layout is the app's
  choice. **The keeper** (`keepLayout(shell, store, { debounceMs, onError, timers })`, `keep.ts`): the app's `store` is
  a port (`read()` synchronous, `write(value)` may return a promise); the keeper restores from it once (a value that is
  no layout, or a read that throws, leaves the shell's own), then writes `shell.save()` `debounceMs` (150) after the
  last layout write; `pending`, `flush()` (writes what waits now), `dispose()` (what waits is dropped). A failed write
  goes to `onError` and the next layout write tries again. Why: every app wrote the same debounce around `save`; where
  the value lives stays the app's. The debounce waits on `timers` when given (a host's clock or a test's), else the
  global ones: a host that runs its other waits on its own clock keeps the layout's write on it too.
- **Named layouts** (`ShellOptions.layouts: { id, label, layout }[]`, `ShellModel.layouts`,
  `applyLayout(id, options?)`): the app's own arrangements; the shell knows ids, labels and values only. The first is
  the default (what the shell starts from without `layout`, and what the resets return to; none: the shell's own).
  `applyLayout` writes one as a `restore` places a layout (the views it lacks, late ones included, at their homes), is
  one undo step when the person's and never clears the steps (a `restore` is from outside; this is the app's own list).
  It returns why not when refused (`Refusal`): an unknown id `nowhere`, the layout already so `unchanged`, the person's
  while locked `layoutLocked`. Why: an app's ready-made layouts were its own command over `restore`; one list makes them
  every app's and undoable.
- **Reset** (`resetLayout(options?)`, in `layout-store.ts`): the default layout, every registered view at its place in
  it (those it lacks at their homes, late ones included), nothing hidden but the on-demand views, no windows, the rail
  shown, the session's last window rectangles forgotten. The person's is one undo step (never a clear of the steps),
  refused while locked (`layoutLocked`) and when nothing would change (`unchanged`). Reset and restore also drop a grid
  asked for before the main area was measured, and what was kept for refs they leave out (subjects, focus, ports).
- **Reset location** (`resetLocation(ref, options?)`, `atHome(ref)`): one view back at its place in the default layout,
  shown (unhidden, its group open and active, the column it is under unfolded, as `show`), the rest kept: into its group
  there when that group is in the layout, else to its def's `home` (`dock`). `atHome` is true when it is shown in that
  group (a view with no place, an instance or a layer, always is). One undo step when the person's; refused while
  locked, `cannotMove` for a view the person may not move (`chosen`), `unchanged` when at home, `nowhere` for an
  unregistered ref. Why: one view dragged somewhere odd should not cost the rest.
- **Modes** (`mode`): `desktop`; `compact` (`auto`, the default, below `compactWidth`, 720, of the shell's own width,
  `setWidth`); `embedded` (by option only): the rail starts hidden, windows open smaller.

### 2.1 The main area's region: the split stage

The main area is itself docked: a region of the same groups and splits around the app's content. A stage is a view; a
sequence, a plot, a diagram dock beside or above it. Why: one layout engine (normalize, sizes, save and restore, the
kept bodies), and a split stage, a strip above the content and a panel beside it are the same operation.

**Docking** (`ShellOptions.docking`: `beside` | `over`; `docking-view.ts`, `free-rect.ts`):

- **Where the main area ends**: `beside` (default; every app until it asks), the tree's leaf, ending where the docked
  parts begin; `over`, the layout's box: the main area on a ground under the docked tree (its leaf an empty slot,
  `data-msui-main-slot`), never resized by a part opening or folding. Why: an app whose content is framed (a chart, a
  document) loses nothing beside its panels; one whose content is a canvas (a camera that recentres) keeps its size, so
  a part opening never resizes the canvas or drops a frame. Compact (§3.7) and Expand (§3.9) dock nothing over it.
- **The free rectangle** (`ShellModel.free: ReadonlyState<Rect>`, `freeInsets: ReadonlyState<Insets>`, its distance from
  each edge of the main area; `contentRect`, the content's share: `free` less the panes beside the content, along the
  path from the region's root to it each pane that shows at its size, `free` itself while none, and `free` while a pane
  other than the content is maximized: a replaced view takes the free rectangle): the part of the main area no docked
  part covers, in the main area's coordinates. Computed from the main area's size (`setArea`; before it, the unmeasured
  area) and the layout's sizes and folds, never measured. `beside`: the whole main area, insets 0. `over`: along the
  path from the root to the main area, each sibling that shows at its size (a column, the bottom group, a group beside
  the main area); a left column folded whole as its edge (`EdgeWidth`, 28 px, `--msui-shell-edge`); the bottom group
  folded as nothing (its button is the rail's, or a handle over the main area); the rail at the right (`RailWidth`: the
  right column's fold); a lower group folded to its header moves no edge; a column whose views are all hidden, nothing.
  Every part folded: the main area less the edges. A new value only at a write that moves an edge (an unrelated write, a
  drag's frame keep the same object, 0 B a frame; a splitter's frame, which writes the layout, makes its two new values
  only, the tree read in place: `_test/free.quick.ts`). Why a state: what to do with it is the app's (a camera's centre
  slides to its middle, a document pads by its insets); the shell does not know what the content is.
- **The content share's insets** (`ShellModel.contentInsets: ReadonlyState<StageInsets>`;
  `setStageChrome({ top, bottom })`, given by the stage's `onStageChrome`, and its state `stageChrome`): from the
  content's own box (its pane in `beside`, the main area in `over`, each inside the pushing bands) to its rectangle
  clear of every part and chrome: the bands over it, in `over` the docked parts and the panes beside it, its port's two
  bottom covers (`bottomLeft`, `bottomRight`), the stage's line (`top`) and bottom row (`bottom`). Under `beside`, the
  content port's insets and the chrome; under a maximize as without it; under a kept replace the replacing view's (it
  lies in that rectangle). One value, a new one only when an edge moves. It is the clear rectangle for a camera and a
  card, not a stage's slot insets (next). Why: every app merged `freeInsets`, `contentRect` and the port's covers by
  hand to centre a camera.
- **A stage's slot insets** (`ShellModel.stageInsets: ReadonlyState<StageInsets>`): `contentInsets` less the stage's own
  line and bottom row (`stageChrome`), the value a stage on the content takes as its `insets`: its slots inside the
  content's clear rectangle, its own chrome not counted twice, under `beside` (the content port's insets) and `over`
  (the docked parts and the panes beside the content too) alike. One value, a new one only when an edge moves (a change
  of the stage's chrome moves none). Why: under `over` a stage given its port's insets lays its chrome under the docked
  parts, and every app merged the two by hand.
- **Drawn** (`over`): the docked parts are opaque surfaces after the ground (they paint over it); the docked tree takes
  no pointer except its parts (groups, splitters, the card), the edge and the rail beside it take it, the main area the
  rest. The main area is no stacking context there (no size containment), so the windows rise over the parts (they stay
  inside the whole main area, as their rectangles are relative to it); its region is one (`z-index: 0`), so the
  content's own layers stay under the parts. **The region in the free rectangle**: the content lies on a ground filling
  the main area (never resized by a pane beside it, away while another pane is maximized), the region's tree over it
  inset by the free rectangle, the content's leaf an empty slot (its share, `contentRect`); the tree takes no pointer
  but its groups and splitters. Why: a split pane lay under the right column and the rail, a maximized pane's header
  under the left column. The main area's other layers (the `over` chrome, a page, a window's maximized pane, the rail's
  toggle, the bottom handle) are laid out in the free rectangle, by its insets on the main area
  (`--msui-shell-free-top|right|bottom|left`, the view's). A drag (§3.10) reads the content's box as its part in the
  free rectangle (`DockBoxes.content`, `free`; from the model, never measured): its edge zones, previews, compass and
  Window drop lie where no part covers it, a window's rectangle still relative to the whole main area. The busy card
  centres on the free rectangle.
- **The ground**: the main area paints the stage's colour (stage › 2 Ink, `--msui-stage-color`) over the whole box under
  the parts, so no other colour shows past a part as it slides.
- **The press focuses the content** (`ShellOptions.focusOnPress`; default on in `over`, off in `beside`): a press in the
  app's content that nothing inside takes (the canvas, a box with nothing focusable; a control, a link, an editable or a
  focusable box takes its own) moves the focus to its focusable group (`[role="group"]` in the tab order: the stage's
  labelled canvas box, stage › 2; the one around the press, else the content's first) without scrolling, unless the
  focus is in it already. In the browser's order: at `pointerdown` (an app's canvas may prevent its default, and with it
  the browser's focus), and again if the browser's focus at `mousedown` lands on the main area while the press lasts (it
  ends at its release anywhere or its cancel; a touch's at its click, its compatibility `mousedown` coming after
  `pointerup`). A focus the content's own `pointerdown` handlers moved (anywhere) is theirs and stays. A press in a
  docked view, a window or a region pane beside the content is theirs. Why: keys the app binds to its content (Escape,
  the arrows) must reach it after a click on it.

**Placements** (`ShellModel.place`, `placements.ts`; `StagePlacement`: `replace` | `beside` | `over` | `off`): an app
shows a view beside its content, over it or in its place with one call, and the person moves it with the same words from
the view's menu or a toolbar. One operation over the region's own (no second docking model):

- **`place(ref, placement, side?, options?)`**: `beside` is a split beside the content at `side` (default the view's
  first: `placements.sides[0]`, else `region.side`, else right), a view in a pane at that side already (a background
  tab, hidden there) shown in it, else moved there at `region.size` (at that side: px, or a share of the free rectangle;
  below) or 40 % (`BesideShare`) of the free rectangle along it, the view moved from wherever it was (a column, a
  window, another pane, nowhere yet); `replace` is the maximize of the view's pane (from off or over the view comes
  beside first), the content away and paused under it; `over` lays the view over the content (below); `off` is its close
  (hidden in its pane; a `stage` view leaves the layout; the `over` view leaves its placement). At most one `over` and
  one `replace`: a new one ends the one before (the replaced view closed where it is). A placement asked before the main
  area is measured takes its share at the first size. Each a move of the person's or the app's (`ActOptions`: one undo
  step, the lock and the chosen views, docking L1). A placement's layout write is the undo step; the maximize is not
  undoable, so an undo does not bring a `replace` back. It answers `{ ok: true, changed }` (`changed` false: it was so
  already) or `{ ok: false, reason }`.
- **Where a view is** (`placements.placed(ref)`, `placementOf`): `over`; on screen in a pane of the region (its group's
  active view, the group open: a background tab is `off`) `beside` at its side (`sideOf`: the first split on the way to
  the content where they part), or `replace` while maximized; else `off`. `lastOf(ref)` is its last placement that was
  not off.
- **The `over` home**: the view over the content's share (`contentRect`; the free rectangle under a `replace`) inset by
  `--msui-stage-edge` (8), a raised frame over the panes and the shell's chrome, under the windows (`OverHost`); the
  content dimmed to `--msui-stage-over-dim` (0.6); its ✕ places it off. A state of the model (`placements.over`), like
  the maximize: never a place in the layout value (a drop on the content's Over, §3.10, is a `place` call); the view
  placed over is hidden where it was, so shown again (Put back, `show`, an undo, a restore) it is back there and no
  longer over; `save()` writes it shown there (as a maximized view is saved shown; `placements.saved`), and a view
  flagged off (`visible` false) or unregistered is no longer over. Its body and what is kept for it (subject, port) stay
  while it is over (`ViewBodies`) and go when it leaves the placement for no place; a view open in a layer (a card, a
  page, a modal) placed over leaves the layer, so its body is drawn once. Why a state: a view over the content is a look
  at it for now, not an arrangement to keep; the stored layout stays one tree.
- **Refusals**
  (`ShellViewDef.placements?: { sides?; refuse?: Partial<Record<StagePlacement, MaybeReactive<string | undefined>>> }`,
  `placements.refusal(ref, placement, side?, by?)`): the view's own reason (read when asked: a state's reason comes and
  goes), a side it does not take (`notAtSide`), and for the person the lock, a view not chosen or kept out of the region
  (`moves.region` false), a view they cannot remove taken off. A refused placement changes nothing. Why: a view that
  cannot sit beside the content (too wide, lacking its data) says so where the person asked.
- **A placed view's size by side** (`region.size?: RegionSize | Partial<Record<StageSide, RegionSize>>`, `RegionSize` px
  as a number or a share of the free rectangle along that side as a string, `'40%'`; `regionSizeOf`): a side's size
  where given, else the one size, else 40 % (`BesideShare`); a stage view shown at its home too. A share given before
  the main area is measured is taken again at its first size (placed or shown at its home), so it follows the window it
  opens in. Why: a view short below and wide at the right, a share that follows the window.
- **Its rows** (`placementRows`): Replace the content, Beside the content (right, left, bottom, top), Over the content,
  Off; the one it has checked, a refused one greyed with its reason. In Move to (§3.10: Beside the content › its sides,
  each a `place`; Replace and Over the content, not the one it has), in `view.place` (`shellCommands`: a row a placement
  and side for each view, a refused row's reason its description and its run blocked by it), and in a view's toolbar
  item.
- **Toolbar items** (`placement-items.ts`, items only: the toolbar an app gives them to draws them):
  `placementItem(shell, ref, labels?)`, a press toggles the view (placed, off; off, to its last placement when it is
  allowed now, else to the first it allows: its first (`placements.first`, below), `beside` at its sides, its first side
  first, then `over`, then `replace`; `placements.pressTarget`), pressed while placed; off with every placement refused,
  the press does nothing and the item is greyed with the last placement's reason (its tip, as `view.place` greys a row;
  following a reason that is a state); a placement refused on the way (a move the refusals could not foresee) passes to
  the next it allows; a press refused at the end (each refused so, or `off` for a view the person may not remove) moves
  nothing and says why in the item's tip until the layout changes, the item not greyed (its menu stays open). Why: a
  press never silently does nothing (a view refusing `beside`, its default). Its menu the placements as a choice
  (refused rows greyed; the rows made again only when a placement or a reason changes, not at every layout write);
  `paneToggle(shell, ref)`, pressed while the view shows (on screen where it is, or over), a press hides it where it is
  or shows it back there.
- **Escape** (§4): one rung, the `over` view's: with a view over the content Escape places it off and stops there, the
  focus back on the content's group when it shows, else on what shows in its place (the maximized pane's first control),
  else the main area; then Expand, then a maximized pane (the shell's ladder, §4). With the focus on nothing (the body)
  the rung is heard too, in the shell last used (§4). `overRung(shell)` gives the rung to an app's own Escape ladder.
- **Motion** (styles §7.1; `followPlacements`, `motionOf`): only the placed view moves, after its placement is drawn: to
  or from `off` a cut, into or out of `over` a fade (`--msui-motion-base`), between `beside` and `replace` (or `beside`
  on another side) a slide from its side; under reduced motion a slide is a fade (and the tokens' durations are 0
  there). Marked on the view's box (`data-placement-motion`). The panes still show and hide at once (maximize).
- **Linked panes** (`PaneLinks`, `pane-map.ts`, app side, DOM-free): sets of pane ids the app keeps in step
  (`link(a, b)`, `unlink(pane)`, `linked(pane)`, `sets`); made with a shell (`new PaneLinks(shell)`, before or after its
  view), the shell draws a link mark on each linked pane (its top's end, named "Linked with …") and offers Link › (each
  other pane that shows) and Unlink in the pane menu; a pane closed (hidden in its place, or out of the layout) leaves
  its links, the view over the content keeps them. What is kept in step (a camera, a selection, a range) is the app's.
  Why: the shell knows panes, not what they show.
- **The pane's label** (`PaneLabel`, `pane-label.tsx`): the app puts it in the lead of a pane's stage (stage §2), at its
  top left, as the toolbar line's block (stage §3.2). It says what the pane shows (`paneTitle`); its button's menu is
  the app's rows first (what the pane shows, as choices), then the pane menu (Maximize first; for the content, Maximize
  alone); a double click on the block beside the button fills the area with the pane and back (`toggleMaximize`). Why
  beside: on the button the first click opens the menu; the menu's Maximize is the keyboard's path. The shell draws no
  grid of panes for a stage: the region splits, grids and resizes them. One toolbar, the active pane's: the stage's
  `toolbarShown` from its port's `active`.

**An over view as a card** (`placements.overFrame?: 'frame' | 'card'`, default `frame`; `placements.cardMax`, default
`CardMax` 960 × 640 px; `OverHost`): with `card` the over host draws the view's body on a raised card (the surface, its
line and shadow), no header (hidden) and no ✕, centred in the content's rectangle clear of the stage's line and bottom
row (`contentRect` less `stageChrome`, as `contentInsets`), at most `cardMax` and `--msui-stage-edge` in from it; a
scrim over that rectangle dims what lies under the card to `--msui-stage-over-dim` (the content not dimmed itself:
`data-dimmed` only when framed, so the line and the row stay as they are). Escape removes it as it does a framed one,
the focus back on the content's group. A property of the view, never of a `place` call: two calls never draw one view
two ways. Why: a drawing over the content whose marks never mix with the content's, one line over both.

**An over view of a size** (`placements.overSize?: { width, height }`, each `RegionSize`: px or a share of the
rectangle): the framed over view at that size, at most the whole of the content's rectangle clear of the stage's line
and bottom row (`contentRect` less `stageChrome`), at its top right, `--msui-stage-edge` in; its header and ✕ as a
framed one's. The content is not dimmed and outside the frame nothing covers it: a pick there reaches the content.
Ignored for a card (`overFrame: 'card'`). A property of the view, as `overFrame`. Why: a view over the content's whole
share dims and covers it, so nothing on the canvas can be picked while it is there; a small view beside the content's
work needs the rest live.

- **The over view's item** (`overItem(shell, labels?)`, `placement-items.ts`: a state of toolbar items, for a toolbar
  line's view segment): none while no view is over the content; else its face (its icon and title, a press opening its
  menu: its placements, `placementRows`' order, the one it has checked; the view's handle, below: a drag from it moves
  the view, `ToolbarItem.attach` marking the button) and a trailing ✕ placing it off ("Close
  <title>", `ShellLabels.closeOver`; pressed with the focus on it, the focus goes to the content's group, else the main
  area). For a framed view too; the app puts it where it wants, as `placementItem`. Why: the thing in focus puts its
  name and close on the shared bar, one line over both.

- **A replace that keeps the content's chrome** (`placements.replaceKeeps?: 'none' | 'chrome'`, default `none`;
  `placements.inPlace`): with `chrome`, `place(ref, 'replace')` draws the view on the content's ground in the content's
  rectangle clear of the stage's line and bottom row (as a card lies), over the content and under the bands
  (`OverHost`), so the line, the row and the bands stay live; the content pane is not maximized (`maximized` stays,
  `contentRect` and `contentInsets` unchanged). The view leaves its place for it (hidden there, saved shown there, as an
  over view); at most one replace: a maximize (any pane's, `maximize`, `toggleMaximize`) ends it, it ends a maximized
  one (closed where it is); its other placements, `off` and Escape (the over rung's, after an over view; the focus back
  on the content's group) give the content back. A property of the view, not a placement of its own. The content keeps
  running under it (pausing it is the app's). Why: a view put in the canvas's place keeps the line and the strips the
  person works with.

- **A grid over the free rectangle** (`arrangeGrid`, `grid(refs, shape)`): the cells are even over the region's box,
  under `over` the free rectangle the docked parts leave (not the main area); `grid(refs, '2x1' | '1x2' | '2x2')`
  (columns × rows) places the content and `refs` as the cells in one call and one undo step, the content first, then
  `refs` in their order; every view of the panes beside the content not among them is closed (its background tabs too).
  Refused with its reason, nothing changed: a count of `refs` the shape does not take (one, or three for `2x2`:
  `gridViews`), a view refusing `beside`, a view it would close that may not be closed (its own `off` reason, or
  `removable: false` for the person). Each cell a stage of its own, composed by the app. Why: a 2 × 2 made over the main
  area came out unequal under `over`.

**A view's handle** (`viewHandle(el, ref)`, `view-handle.ts`, or `data-msui-view-handle="<ref>"` on an element the app
draws: a grip in a body, a chip on the line): a press on it moved past the slop starts the shell's drag of that view
(§3.10; the content's Over and In place among its targets for a view with `placements.drop: 'stage'`), a view in no
place of the layout too (over the content, off, never shown); the drop is one undo step, Escape cancels. A view over the
content or in its place dropped on the group its tab is hidden in goes back there (`StageDrop` `home`: its tab there is
no place it is at, so never "already there"; one `place(ref, 'home')`). A press without a drag (a click, Enter or Space,
Shift+F10) opens the view's places under it as a menu (`placementRows`), the focus in it when the keys opened it, back
on the handle when it closes; a handle whose press is its own (`data-own-press`: a toolbar button whose menu is the
places already) only drags. `viewHandle` makes an element that takes no focus a button in the tab order (`role`,
`tabindex`, Enter and Space pressing it) and marks its menu (`aria-haspopup`); it returns what undoes it. The mark is
read by the shell's press listener (`DockDrag`, the desktop's: the drag) and by `handleMenus` (`handle-menu.ts`, the
shell's root in every layout: the menu, compact too), so a handle's name, role, keys and menu are in the first load, and
the drag loads as any drag's (§3.10). Why: a view drawn by the app moves as one the shell frames.

- **A view's first placement** (`placements.first`, `firstOf`): the placement a press of its `placementItem` (and
  `pressTarget`) takes first, a band at its first edge, then its others in the order beside (its sides), over, replace;
  default `beside`. Its last placement still comes back first once it had one. Why: a view whose first place is over (a
  drawing laid over the canvas), not beside.
- **A docked home** (`placements.home: true`, its def's `home` a docked group; `homeBound`, `inHomeGroup`): its home
  follows where the person put it (docking L2): the docked group it lives in when it is placed (a column's, the
  bottom's; that group gone, the edge it was in), its def's `home` only when it was never moved. Placed on the stage it
  leaves its tab (beside, a band: out of its group; over, in place: hidden in its tab's place), its group showing the
  next view; `off`, a close of it placed (its pane's ✕, a band's: one rule for closing it), and `place(ref, 'home')`
  (any view with a group to go back to) return it there (out of over or in place, its maximize ended, `dock` at its
  `order`), shown and active, one act (one undo step for the person). The way home is a move: under the lock the
  person's `off` or close hides it where it is, the app's (`by` unset: the app's, as every act) still goes home. The
  focus that left with the view (its frame, its pane, a menu's button gone with it) goes to its tab there; the focus
  anywhere else stays. Undo of a return puts the layout back: from beside or a band the view is there again; over the
  content, in its place and a maximize are states, not the layout (above), so undo of a return from them leaves the view
  hidden in its tab (Put back shows it), or beside, not maximized. Why: a part that lives in a column and is taken out
  over or beside the content goes back where it was.

**Bands** (`band` placement, `bands.ts`; `BandNode`, `MainNode.bands`): a view laid along one edge of the content, as
part of the stage rather than a panel beside it (a track over a canvas, a ruler, a colour bar).

- **A placement**: `place(ref, 'band', edge)` (`top` | `bottom` | `left` | `right`; default the view's first edge), a
  move (`DockTarget` `{ kind: 'band', edge, size? }`, checked as a move into the region). A view says where it may lie
  (`placements.edges`, default `DefaultBandEdges`: the top and the bottom) and refuses the rest with its reason
  (`placements.offEdge`, else `notAtEdge`); a refusal changes nothing. `home: 'band'` places it at its first edge at
  `show`. Closed or `off`, it is hidden in place; Put back returns it to its edge, its mode and kept size (a view with
  `remember: false` leaves the layout instead). Why: the person's Hide must not lose a band for good. Placed `over`, it
  stays hidden in its band; placed `replace`, it leaves for a pane and its band is kept: placed `off` it goes back there
  (hidden), laid at that edge again its mode and kept size come back.
- **The order**: bands at one edge stack in the list's order, the first nearest the edge; a band moved to another edge
  goes last there (its mode kept, its kept size kept along the same axis); `bands.nearer(ref)` moves it one step nearer,
  past a band of its own mode only (pushing bands lie nearer the edge than those over the content, whatever the order),
  and Nearer the edge shows only where it can (`bands.nearest`).
- **Over or pushing** (`band.mode`: the view's default, `over` unless it says; the person's in its menu,
  `bands.setMode`): `over` lies on the content, its backdrop the content's colour at 70 % (`--msui-stage-color`) fading
  past its inner edge over `--msui-stage-band-fade` (8), the faded part taking no pointer; `push` is a pane at that
  edge, opaque in the content's colour, a hairline on its inner edge, the content's own box inset by it, never a pane
  beside it (`--msui-shell-push-*` on the main area, the content's margins: in `beside` the pushing insets, in `over`
  the bands' inner edges from the main area's). Where they lie is the model's (`bands.geometry`, `band-view.tsx` draws
  it): along the content's own box (the docked rectangle less the panes beside the content), in both dockings, so a band
  never covers a pane beside the content; the pushing bands first from its edges (nearer the edge than the bands over
  the content), then the bands over the content from what they leave; at an edge in their order; top and bottom the
  box's whole width, the sides the height between. `contentRect` is that box less the bands that show (folded or hidden:
  none); the free rectangle (`free`, `freeInsets`) is the docked one less their insets. The shell's own layers keep to
  the docked parts (`--msui-shell-free-*`, `bands.dockedInsets`). Under a `replace` the content is away (paused under
  the view) and so are its bands and their stack, back when it ends. A layout write that moves no band computes no
  geometry (`_test/free.quick.ts`).
- **Its size is its content's** (the fit): the view measures what its content takes across the edge (its frame at its
  own extent, one observer: `bands.setContent`, an input; before it, the view's `region.size`, else
  `DefaultBandSize` 96) and the band takes it, at most `band.maxShare` (`ShellOptions.band.maxShare`, 0.4) of the whole
  main area along it (not of what other bands leave; `bands.capOf`), the rest scrolling inside it. A drag on its inner
  edge (a `separator`, the arrows by 16 px, 64 with Shift) sets a size the person keeps (`bands.setSize`: from one 24 px
  line, `MinBandSize`, up to the cap; written once a frame, the gesture one undo step); a double-click fits it again
  (`bands.fit`: a view that fits itself does, `setFitter`, else the kept size is forgotten). `resize(band's id, px)`
  keeps a size too. Along its edge the view takes the whole band: upright (left, right), its body's content is the
  band's height, a definite one (over or pushing alike), growing with a taller content (it scrolls with its padding).
  Why: a content of `height: 100%` (a bar standing upright) drew at no height.
- **Little chrome**: no frame header (its body the view's, `ViewPlacement` `band`); at its end (the right end across,
  the bottom end upright, offset by the view's `band.end` px so it lines up with the view's content) its fold
  (`foldBand`) and, while its menu has rows, its menu (⋯, `layoutMenu`): no title (the tips name the band), no box (each
  button its own see-through ground, the canvas's colour at 60 %), shown while the pointer is over the band or the focus
  is in it (`data-shown`), in the tab order. Why no title and no Fold row: the band reads as content; a label and a menu
  repeating the button beside it are noise. Its menu (`bandMenu`, on ⋯, a right-click anywhere on it, Shift+F10 or the
  menu key with the focus in it): Unfold (a folded band's button only); Over the content or Pushing it (a choice,
  `bandOver`, `bandPush`); Move to › its other edges (`bandEdge`, a refused one greyed with its reason); Nearer the edge
  (not for the nearest, `bands.nearest`); Hide (a view the person may remove: hidden in place); Put back ›. The layout
  rows only where the person may move it.
- **Folded, it takes no room** (`bands.fold(ref, folded)`, a visibility act: the person's while locked too, one undo
  step): the content gets its height (or width) back, the free rectangle is not inset by it, and its 24 px icon button
  (the view's `icon`, its title the tip, `unfoldBand` its name; a press unfolds it, its menu on a right-click or
  Shift+F10, Unfold first) joins one corner stack (`CornerStack`, stage §2) at the app's corner of the content's share
  (`contentRect`) (`ShellOptions.band.foldTo`, default the top right; `bands.foldTo`), `--msui-stage-edge` in, over
  every band and its fade; the app's own parts (`ShellView`'s `bandCorner`) in it after the folded bands, in their
  order. Never gone: a folded band always has its button (past `max`, behind "N more"); folded with the focus in its
  body, the focus goes to that button once drawn (the app's place too), else to the "N more" it is behind, else (no
  stack: a pane maximized over the content) the main area (dom §7). With `band.foldTo: 'app'` the shell draws no stack:
  the app places `FoldedBands` (exported from `shell-view`), say first in its stage's top-right column, so the buttons
  never lie over that column.
- **A cap per edge** (`ShellOptions.band.maxOpen`: the most bands open at each edge, a value or a `ReadonlyState`
  followed; default none): opening one more at an edge that shows its cap folds the band there opened first, by the
  session's order of opening (a band moved to the edge, or whose view comes back, is the newest); `place`'s result names
  them (`{ ok: true, changed, folded }`); a lower cap folds the oldest at once, a higher one unfolds nothing. Kept by
  every layout write and the starting layout (the model's own `BandCap`, not on its surface), so the person's opening
  and its fold are one undo step; a flag or a cap that changes writes only when a band folds. A write that leaves the
  open bands and the cap as they were allocates nothing there (the order kept as refs and edges compared in place, the
  bands found without indexing the unfitted layout, an instance's id read without a copy: `viewIdOf` keeps the ids it
  sliced, a bounded few, `_test/free.quick.ts`): a splitter's frame writes the layout. Why: the person asked for the new
  one; folding the oldest keeps both one press away.
- **A band's header** (`ShellViewDef.band.header?: BandHeader`, default none: the little chrome above): one 28 px line
  (`BandHeaderSize`) at the band's top, the body under it: the view's icon and name, its words (`header.subtitle`, a
  state), its own controls (`header.controls()`), then at its end the edge's bands as one icon menu (`edgeMenu`,
  `bandsAt`: every band at that edge, shown, folded or hidden, and every view whose home is a band and that may lie
  there; ticked while open; a row folds an open one, else opens it: unfolded, shown, or placed there), its fold
  (`foldBand`, `unfoldBand`, `aria-expanded`) and its close (`close`, hidden in place; not for `removable: false`). Its
  size is its content's and the line's. With a header the end chrome is not drawn (its menu stays on a right-click and
  Shift+F10), and folded it is its header line alone (`BandBox.folded`, 28 px, the body hidden and kept), never a corner
  button; folded with the focus in its body, the focus goes to its header's fold. Closed by its ✕, the focus goes to the
  next header in the edge's stack (its menu button), else the previous one, else the main area. Folded, it has no resize
  bar (its kept size stays); open, it never resizes below its header line (`bands.minOf`). A row of the edge's menu that
  shows a hidden band and unfolds it is one undo step. Over any stage it keeps the surface's tone and ink
  (`--msui-surface`, `--msui-text`), over the content or pushing it. Why: a track's name and controls on one line at its
  top, its edge's tracks in one menu; its words read over a dark scene.
- **The content keeps its chrome past them**: the content's pane port (`panePort('content').insets`) has the bands over
  it as `top`, `right`, `bottom`, `left` (folded without a header, hidden or pushing: none; a band folded to its header
  line covers that line; a pushing band makes the content smaller instead), so a stage given those insets keeps its
  corners, its line and its hover label past them (stage §2).
- **By drag and Move to**: the content's compass has an outer guide at each edge, a band there (its pictogram a strip
  and the content's dashed edge, "Band at the top"; greyed with its reason where refused), and Move to a row for each
  band edge (§3.10).
- **Hover from a band**: the pointer over a band drives the hover label of the content's stage (`relayHover`, stage §2,
  The relay; the stage found in the main area as the pointer comes, made again when it changed), so what the band points
  at is labelled where the content's own hover is.
- **Saved with the layout**: a band is a group of one view in `MainNode.bands` with its `edge`, its `mode` (the
  person's; none: the view's `band.mode`, else `over`), its `size` (a kept size; none: it fits) and `folded`; a stored
  band of a wrong shape refuses the layout (`validateLayout`); a stored size under one line is one line (`normalize`),
  one past the cap draws at the cap.

**The layout and the app meet at ports** (why: the shell is generic, the app's state stays the app's; neither reaches
into the other):

- **A pane's id is one kind everywhere**: `content` or a view's ref (`maximize`, `maximized`, `activePane`, `panePort`,
  `paneStatus`, the commands, `PaneMap`); a region group's id is the layout's, not a pane's (`paneNode` maps a pane to
  it). Why: two kinds of id for one thing (a group id here, a ref there) were mixed up at every call site.
- **Pane port, layout to pane** (`PanePort`, `panePort(pane)`, one a pane; a view gets it as `ctx.pane`, the app's
  content as `main`'s `pane`): `id`; `status` (`PaneStatus`: `active`, `hovered`, `focused`, `maximized`, `several`:
  several panes show, not one alone or maximized; a group whose views are all flagged off or hidden is none), one state,
  told only when a field changes; `insets` (`PaneInsets`: how much of its bottom-left and bottom-right the shell's
  `over` chrome covers, for the pane in that corner of the main area of those that show, both for a pane shown alone;
  none in a window); and what a person does to it: `toggleMaximized`, `float`, `close`. **Pane to layout**: only
  `setTitle` (an instance's own title, "Stage D": frames, tabs and windows show it, `paneTitle`). **A reactive title**:
  `setTitle` takes a text or a `ReadonlyState<string>` it follows in place (a document's name, the selection's summary);
  a view calls it as it renders and gives the undo to its cleanup, so the title is the view's while it shows and the
  view's name (`title`) otherwise. The last set wins; an undo takes only its own back, by who set it, not by the text.
  Why: a view's title follows its model, and the heading's text changes with nothing redrawn. What a pane shows on its
  status or insets (its toolbar while active, a bottom bar kept clear) is the pane's. Hover and focus are the view's
  inputs (`setPaneHovered`, `setPaneFocused`), the `over` chrome's widths too (`setOverChrome`), fed by the region and
  by each window (and a window's pane maximized); headless they stay off. A splitter is the layout's: pressing, focusing
  or hovering it changes no pane (resizing is not choosing).
- **What a pane holds is the app's** (`PaneMap<T>`, `pane-map.ts`, app side, DOM-free): the app keeps its own entry a
  pane (a stage's model, a plugin), keyed by pane id; `active` is the active pane's entry, from the shell's `activePane`
  (any state of an id). A shared toolbar acts on `panes.active.value` and posts its result with the pane as the
  message's scope (status §1). The shell never stores a pane's content.
- **Layout**: `MainNode.root?`, the region's tree: groups and splits around the one `content` leaf (`ContentNode`, the
  app's `main` render). No tree: the content alone. `MainNode.bands?`: the bands (below, Bands). `mainNode`,
  `inRegion(group)` (a band's group too), `regionHas(node)`.
- **Invariants** (`normalize`, the main area's rule one level down): exactly one `content` in a region with a tree, none
  outside it, put back at the left when lost; the node holding it takes the rest; a tree that is only the content is
  none; panes are at least `MinPaneSize` (64: a strip above the content is a few rows, not a panel).
- **Sizes within the main area** (every layout write: `setArea`, `resize`, `split`, `move`, a restore; `clampRegion`
  runs in `ShellModel`'s one write path): in each split, the sized panes leave the one taking the rest its least (its
  even share of the room, at most `MinMainSize`); over it, the pane being resized (and its grid peers) gives way first,
  then the rest shrink in proportion, each at least `MinPaneSize`. Why: a main area made smaller must not squeeze the
  content to nothing; a lined-up grid shrinks line by line and stays one.
- **Canvas views** (`ShellViewDef.canvas`): a canvas, not a panel: alone in its pane it has no header (the frame is
  named by its title); with tabs, its tabs. One canvas a stage view or viewports of one canvas is the app's choice (a
  page has about 16 WebGL contexts); the shell only gives each its body and size.
- **Homes**: `stage` (beside the content: `region.side`, default right, `region.size`) and `band` (at its first edge:
  Bands, below; `region.size` its size before it measures its content). Placed at `show`, not at registration. A view's
  region fields are one object (`region`), apart from where it goes (`home`) and what it is (`canvas`). The content's
  top is a band's, never a home of its own: a view along the content is a band at the top. Why: one way to lie along the
  content, at any edge, over or pushing, rather than a top slot the app placed and a split.
- **Operations**: `split(ref, side, of = 'content', size?)` (beside the content, a region group, or a view's pane; a
  placed view moves, from the right column, a window, another pane); `maximize(pane)`, `toggleMaximize(pane)`,
  `maximized`: one pane alone in the main area, Escape back; a region pane (`content` or a view in a region group: the
  others away and paused; maximizing a group's other tab shows it), or a window's view (out of its window over the main
  area, `MaximizedHost`, its body kept and back in its window after; the other windows inert and paused); nothing for a
  view that is no such pane (docked beside the main area, a band). The shell's chrome stays: maximize is the pane's,
  expand the shell's (§3.9). Panes show and hide at once, no slide (the slide is a panel's, folding beside the main
  area; panes sliding out in turn drew every layout between). It ends at any layout write that leaves it no such pane
  (closed, docked out of the main area, restored without it), that moves it between a window and the region (floated,
  docked), when a view is shown or moved into the region outside its group (it would stay hidden behind it; a band over
  a maximized content shows), and on reset. `activePane`, `setActivePane` (the pane last pressed or focused, in the
  region or in a window; `paneNode` maps a region pane to its node): back to `content` at the write its ref stops being
  a pane (closed, docked out of the main area). Both follow a tab switch in their group (the view it shows now): they
  name what shows. Commands: `view.maximize-pane` (enabled with several panes or the active one in a window),
  `view.close-pane`, `view.grid-panes` (the active pane).
- **Close**: a view closed in the region or a band is hidden in its place (a hidden place, no pane: §2, close); a
  `stage` view closed anywhere, or a `band` view out of its band, leaves the layout, shown again at its home.
- **Windows** may hold a stage view (a detached 3D window): its body moves between the window and the region without a
  remount, its chrome its own; a press or the focus in it makes it the active pane.
- **Menus**: a pane's (`paneMenu`, its header's right-click): Maximize or Show every pane, Split right and below (a
  group of several), Arrange as a grid, Float, Dock right (any view: into `RightGroup`), Close. A view elsewhere has the
  placements in Move to (Beside the content › its sides, a band at each edge, Replace the content, Over the content:
  Placements, below). A band's menu is its own (`bandMenu`, Bands). A layout row shows only where the person may move
  the view (§2, chosen views and locks), Arrange as a grid not while locked.
- **What the base leaves to the app** (the shell and the stage are a base an app composes, not an app): the rail
  toggle's mark (`railToggleIcon`, default the app's Home icon, §1), the shell's active-pane mark (`paneMark`, off by
  default; the app names the panes that are peers), the stage's empty mark (`Stage`'s `emptyMark`, none by default;
  `GlassEmptyMark` is opt-in), what a pane holds (`PaneMap`), what a message is about (status scopes), and whether one
  button maximizes a pane and expands the shell (both, called by the app).
- **Toolbars are the app's to place** (not decided here): each stage keeps its own slots (a toolbar per pane, shown from
  its port's status: `Stage`'s `toolbarShown`; its bottom bar clear of the shared chrome: `Stage`'s `insets`), and
  `ShellView`'s `over` has a status and a corner once over the whole main area (a shared toolbar follows the app's
  `PaneMap`). The shell's own marks: a hairline between panes, and, where the app asks (`paneMark`), an accent line
  along the active pane's top edge while two or more peers show (the open tab's mark): peers are the panes the app names
  (`true`: every pane), the stages a shared toolbar acts on; a panel beside the content is none, and an active panel
  marks none. Why: the mark says which pane a command acts on; beside one stage there is no choice, and a line over the
  content for a notes panel beside it was noise (the authors: "only use it where it actually makes sense"). Storybook
  shows per pane, shared, mixed and active only.
- **A grid** (`SplitNode.grid`): a split whose children are splits of the other direction with as many children each,
  lined up: resizing a cell resizes the cell at its place in every line, so a line across the grid moves as one. Kept
  only while the shape holds (normalize drops it when a pane is split or closed). A cell's splitter lights its line's
  others with it (hovered, focused, dragged: `data-linked`, `gridPeers`), so the line across reads as one.
  `arrangeGrid(columns?)` (the pane menu's Arrange as a grid, `view.grid-panes`): every pane that shows, the content
  first, in columns filled top to bottom, equal sizes over the region's box (the free rectangle under `over`) (asked
  before the main area is measured: again at its first size, unless a reset or a restore came first); a full grid is
  lined up, one with a short column is not. A group that does not show keeps a place after the grid's lines (no room;
  the grid is then not lined up).
- **A drag** moves a view beside the content, onto a pane's edge or into its tabs (§3.10), as the layout menu does.

## 3. The views

`ShellView` (`shell-view.tsx`): the root (a size container), the docked tree or the compact layout, then the layers. The
main area (`[data-msui-shell-main]`) is made once and moved between the desktop and compact layouts: the app's view
keeps its state (a canvas is not rebuilt).

### 3.1 Views and their bodies

- **One frame** (`ViewFrame`): a header (the title or a group's tabs, the view's `kind`, its `actions`, a ⋯ layout menu,
  a ✕) over one body (`viewBody`: a `ScrollArea`, or with `fill` a box the view fills, padded as the scrolling body is,
  so a fill view's rows sit on every view's column; a fill view that holds frames, a tree over an inspector, pads
  nothing: each frame pads once and scrolls to the view's edge, its scrollbar in the side padding; a list that fills a
  frame reaches through its padding, `--msui-scroll-edge` being the view's padding). The same in every place
  (`placement`: `docked`, `window`, `card`, `page`, `modal`, `sheet`; the view reads it from its context). Why: a view
  looks the same wherever a person puts it.
- **The panel header is one pattern** (the author's look, 2026-11-26): beside the rail (`data-head="rail"`) a view's
  header is the rail's padding (`--msui-shell-head-inset`) over a row as tall as a rail item (`--msui-shell-head-row`,
  the step's button), their sum `--msui-shell-head`; its title, actions and ✕ are centred in that row, so on the rail's
  first item. The tokens are the shell's (`.shell`, and `.dock` where the steps set the button); no view sets its own.
  Why: a header 36 high with its content centred sat half the padding above the rail item's centre.
- **A header stays while its body scrolls**: the frame's header and body are this rule; a panel inside a view (a list's
  inspector, a section's details) takes it as `PinnedHeader` (its header a row outside the scrolling element, the body a
  `ScrollArea` under it), never a sticky row of its own. Why: a header that scrolls away with its body loses what the
  body is of.
- **The tree is rebuilt only when its structure changes** (`sameShape`: nodes, order, direction, the rail's group);
  which nodes show and which are folded, which takes the rest, the sizes and the splitters' sides are written in place
  (`applyState`, a size only when it changed; whether a node shows asked once a node). `applyState` runs only when what
  it reads changes (its tree's nodes, sizes, folds and views, what shows, the rail, its sources): a window's move and
  the other tree's drag skip it. What the rebuild makes anew is marked again after it (the active pane, `onBuild`). Why:
  rebuilding moves the main area (the app's canvas), which drops the focus in it and ends a splitter's drag; folding a
  split column or hiding the rail must not.
- **What is derived follows every source it reads and changes only when its result does** (the rail's buttons and fit, a
  window's rectangle, the bodies kept): a drag's frames write the layout, and only what the drag moves is written.
- **Bodies are kept across moves** (`ViewBodies`): a view's body is made once, in a scope of its own, and handed to the
  frame that shows it now; released by every frame it is paused and detached, not disposed. It is disposed when the view
  leaves the layout and every layer. A frame (`KeptFrame`) holds the body in a `Kept` (dom §1): taken the first time the
  frame shows it (`open`), hidden and paused while `open` is false (a group folded to its header, a band folded) or the
  frame is paused, the focus in it then going to the header's fold button, else its first control. Why: a scroll, a
  draft or a plot's zoom survives popping out, docking back and folding.
- **What drags** (§3.10): a tab (its view), a docked view's header (its view), a group header's empty part (its group,
  `moveGroup`: a header with tabs), a rail button or a folded edge's button (its view), a band's end (its view: the band
  has no header and no title, D10, so its fold and ⋯ are its handle; a click on them stays theirs, a press moved past
  the slop drags the view to the same targets as any view's, another edge's band among them), a window's header (its
  window: §3.4); only for views the person may move (`mayMove`: chosen, not locked), else a press stays a click. Under
  `locked` a chosen view's press, moved past the slop (or held, on touch), starts nothing and says `layoutLocked` once
  in the polite status; a fixed view (not chosen) says nothing: it is the app's frame. Not a header's buttons or fields.
  A tab, a rail view button and an edge button carry their view's ref (`data-ref`): the drag reads it. Why: titles
  repeat (two instances, two views of one name), and a badge changes the name.
- Every frame has a ✕ (`close`, as the person's act): a docked view's hides its open view where it is, in every group,
  the rail's too (its column stays; the rail's buttons fold it; an on-demand view's goes back to the view it was shown
  over, §2), a pane's hides its views, a window's hides its views in it, a card's, page's and modal's close it. A view
  with `removable: false` has no ✕ (nor Remove from layout, nor a row in Put back ›: the person never hides it); its
  group's fold button stays, and a window whose open view is such has no ✕ (a window's ✕ docks nothing and hides
  nothing: absent, the simpler). The layout menu (Float, Dock, Split below, …) is a right-click or Shift+F10 on the
  header (and on a tab or a rail button); a ⋯ button for it only with `ShellView`'s `viewMenu`. Why: closing is what a
  header's button is for; moving a view is rarer. The person's ✕ or Remove from layout (`close` by the person) says
  "<title> hidden. Put back from ⋯" (`hiddenMessage`) in the polite status (`ShellModel.said`, said by the announcer,
  dom §7); the app's close is silent. Why: nothing else says a hidden view is not lost.
- **The header's order** (a docked view's): the title (or tabs), its `kind`, the view's own actions, ⋯ (the layout menu:
  Fold, Move to ›, Float, Dock right, Remove from layout, Reset location, Layouts ›, Reset layout, Put back ›), then at
  the outer end ✕ and the **fold button** (the group's: it folds the column to its edge or into the rail, a lower group
  or the bottom group down; a folded lower group's unfolds it, "Unfold <title>"), in that order, for every app (no
  option). A group of one view shows both; a `removable: false` view has no ✕. Why: ✕ is the open view's (it hides it,
  never folds), the fold the group's: two acts, two buttons; the button that puts a part away is at the end.

### 3.2 The rail

- **The rail group** (`railGroup`) is the top group of the docked column at the shell's right edge (the last child of
  the root row, or its column's first). Its strip is the rail: a column of icon buttons, full height at the shell's
  right edge, 40 px wide; tooltips name them (`data-tip`).
- **Order** (`railEntries`): `head` views, the `strip` views, rail items by `group` (in the order of each group's first
  item, by `order` within), `foot` views, items without a group, the rail's Hide button, then `corner` items (the
  shell's bottom-right corner; kept when the rail runs short); sections a hairline apart, the foot at the bottom.
- **Steps by the shell's height** (CSS container queries, nothing measured): buttons 32 from 620 px, 28 from 520, 24
  below; a captioned item a caption (12) taller. `RailSteps` (`rail.ts`) holds the same numbers for `fitRail`, kept
  equal to `shell.module.css` by its test.
- **More**: when even the small step does not fit, `fitRail` takes out the entries with the highest `priority` (default
  their position, so the foot goes first; later first on a tie) until the rest and a More button fit; More opens them as
  a menu. Measured by one `ResizeObserver` on the rail, recomputed when the rounded height or the entries change.
- A press on a view's button selects it, or folds the column when it is the open one (`select`). **The right column
  folds into the rail**: folded (its rail group's fold), none of its groups shows and the rail stays, its buttons the
  column's views: its lower groups' views join as a section of their own (`column`, after the strip; a press unfolds the
  column on that view). Never a strip beside the rail: the rail is the column's edge already. Folded by its header's
  fold with the focus in it (a press, Enter), the focus goes to the button that brings it back (dom §7): its open view's
  rail button, or the rail's More when that button is under it (the rail out of room); the left column's to its view's
  button on its strip, the bottom group's to its fold button; with none shown, the main area, never the page. Why: its
  node is hidden, and the focus on it went to the page. The open view's button is its background only (`aria-selected`).
  A press leaves no hover shade until the pointer leaves the button (`data-pressed`, cleared as the pointer leaves or
  enters). Why: the hover step is one from the selected step, so a press that folds the column read as open under the
  pointer.
  A view's badge is on its button (§2, Badges), read in its name.
- **A changed view's mark** (`ShellModel.markChanged(ref)`, `changedViews`, `changed-views.ts`): an app says something
  changed in a view out of sight (a result arrived, a list grew); a 6 px accent dot (`data-changed`, drawn by the
  shell's style: inside the shell only; `CanvasText` in forced colors) at the top right of wherever the view's button or
  header stands: its rail button and its tab, the left edge's folded button, the compact bar's button, the fold button
  of its group folded to its header (a single view has no tab), and a button that stands for several views when any of
  them is marked (the folded bottom's, the rail's and the compact bar's More, whose menu rows read it too); until the
  view shows; a view showing is never marked. Read in the button's name (`labels.changed`: "Notes, changed"); a badge
  drawn over it. Whether a view shows is its body's activity (`ViewBodies`: in a frame that is shown and not paused), so
  a shell with no views drawn marks and never clears. A mark goes with its view: unregistered, or out of the layout and
  every layer (an instance closed), it is forgotten, so the view shown again is not marked from before; a ref that is
  not there is not marked (an unknown one warned). Why: a badge counts what the app counts; the mark only says "look
  here", and goes once looked at.
- **The foot's bottom button**: with `ShellOptions.bottomFold` `rail` (default), the folded bottom group's one button
  (§3.3) is the foot's first section.
- A view button's context menu (or Shift+F10, the menu key) is `railMenu`: Hide, **Put back <title>** for every hidden
  view (not an on-demand one; where it was hidden; an instance back as itself, its key kept: the rail is where every
  folded thing lives, and a group of only hidden views draws nothing to put them back from), Hide the rail, then the
  layout rows (Reset location, Layouts ›, Reset layout: §3.1); Move to › first, for a view's button. A press on a button
  and on a tab is the person's act; showing a view is no undo step, folding and unfolding are.
- **Put back is always in reach**: every hidden view (not an on-demand one) has a Put back row the pointer reaches from
  a visible control in every layout. Every frame's ⋯ and pane menu end with **Put back ›** (`putBackMenu`), its submenu
  every hidden view's row, not only its group's; the rail's foot has a Put back button (eye) only while a view is hidden
  and no frame shows whose ⋯ could put it back (a group open: not folded, its column not folded or gone with the rail, a
  view showing; a canvas alone in a pane has no header, so it does not count); where the rail is not drawn (no rail
  column, or `layout.rail` false), the main area's top-right corner has it on the same condition (`MainCorner`, before
  the rail's toggle; not in compact). Why: a group of only hidden views draws nothing, a column of them folds to its
  edge, and with only the content left no frame shows a ⋯: a view hidden there would be lost. A tab's (Shift+F10 too) is
  the menu of where it is: the view's docked or in a window, the pane's (`paneMenu`) in the main area and its top
  overlay.
- **The rail's toggle** (`railToggle` prop, default on): a Hide button (`railHideIcon`: Lucide's `panel-right-close`, a
  panel closing toward the rail's side, the shell's end edge; `panel-left-close` where the shell's direction is
  right-to-left (`isRtl`, read once the rail is in the document), the rail then on the left; the rail menu's Hide the
  rail the same icon; never the eye-off, a thing's visibility everywhere else, nor the fold's chevrons: "Hide the rail
  and the views beside it") ends the rail's foot; with `layout.rail` false the rail and every group of the right column
  are gone, and a star button in the main area's top-right corner (`RailToggle` in `MainCorner`, "Show controls", not in
  compact) shows them again. Why the words: v5's `showControls` (the author, 2026-11-30). The same in embedded, where
  the rail starts hidden. Showing a view of the rail group shows the rail too.

### 3.3 Docked groups and splitters

- The tree renders as nested flex splits; a sized node takes its size (`--msui-shell-size`), the node holding the main
  area (or, in a column without it, the first that shows open) takes the rest. A node with nothing to show is
  `display: none`.
- A docked group is a surface with a hairline on the main area's side (`data-toward` on its node, from the innermost
  split that holds the main area in another child: a left column's on its right, the rail's column's on its left, a
  bottom group's on its top; the left where there is none), and above it when it is under another in a column. The rail
  group's frame has the rail header (`styles §8`); a **lower group** (any group not at the rail) shows a 32 px header
  with a row of labelled tabs when it has several views (a `tablist`; a press on the open tab folds the group to its
  header), its title otherwise. **Tabs give way, ✕ does not**: a tab is whole while the strip has the room; in a narrow
  one the tabs shrink, each label (`tabLabel`) ending in an ellipsis down to its icon and a few letters, so the header's
  ✕ and menu stay whole and no tab is cut against them; a shortened label is `data-tip-overflow` (its whole text in the
  tooltip), and a badge sits inside its tab's end with its room in the tab's least width. Why: a strip that scrolled
  under the ✕ cut a title mid-letter.
- **What a folded group draws: as little as it can, never twice** (the main area is the centrepiece): an edge container
  folded whole draws none of its groups in the tree. **The right column** folds into the rail (§3.2). **The left
  column** folds to its edge (`LeftEdge`): a strip `--msui-shell-edge` (28) wide at the shell's left, a vertical
  `toolbar` of its views' 24 px icon buttons (its lower groups' views too, a hairline between groups), each with its
  badge and its title as the tip; a press on a button unfolds the column on that view, on the strip's own part unfolds
  it. **The bottom group** folds to one button (`BottomFoldButton`): its icon (`panel-bottom`, or its one view's), the
  sum of its views' badges, their titles in its tip and name ("Output · Notes, 4"); a press unfolds it on the view it
  showed last; where: `bottomFold` `rail` (the rail's foot; the handle when no rail shows) or `handle` (`BottomHandle`:
  a tab at the main area's bottom edge, 8 px in from the group's start, raised as the stage's pills); the main area at
  full height. **A lower group** folded on its own shows its 32 px header inside its column (its tabs, ✕ and its unfold
  button); a press on the header's own part unfolds it; its body is hidden and paused by its frame's kept part (`Kept`,
  dom §1; made when the group first unfolds, if it started folded), and the focus in the group as it folds or unfolds
  goes to the new header's fold button (the press's), else its selected tab (dom §7). Desktop only (compact has the
  sheet). Why: a strip beside the rail repeated its buttons, a band across the main area took its room (gate 0b, the
  authors).
- **A kept body goes back to the frame it was taken from** (`ViewBodies`): a frame in a paused group (folded) does not
  follow the layout, so a pane can take the view's body meanwhile; when that pane lets go, the body returns to the frame
  still there (a mark holds its place). Why: a view moved back into a folded group after a restore showed its header
  without its body.
- The view menu (`viewMenu`) of a docked view: Fold (its group open), Move to › (§3.10, §4), Float, Split below (its
  group has another view), Move up / Move down (in a column), Dock right (any view not in the right group), Move to each
  open window, Remove from layout (single: `close`), then the layout rows (`layoutRows`, docking L1, D11): **Reset
  location** (`resetLocation`; greyed with `atHome`'s reason while the view is at its place; only for a view the person
  may move), **Layouts ›** (`ShellOptions.layouts`, each applying one, shown with two or more; a single choice: the one
  applied last is checked, `ShellModel.currentLayout`, until the person edits the layout (a move, fold, resize, close or
  undo of theirs), then none; the app's writes (a late view, a part's fold, a refit on resize) keep it; the default is
  the mark at a fresh start and after a reset) and **Reset layout** (the last two not while locked), and Put back ›
  (every hidden view; last, from every frame). Its layout rows show only where the person may move the view there
  (`mayMove` and the view's `moves`: a target never offered rather than refused); under `locked` a chosen view's menu
  has one greyed row, "The layout is locked", in their place (a fixed view's menu: silent); every row is the person's
  (`by: 'person'`, one undo step). A tab's and a rail button's menu (`railMenu`), a lone view's header's and a pane's
  (`paneMenu`) carry the same rows.
- **Splitters** sit on a sized node's edge toward the node that takes the rest (`role="separator"`, focusable): a drag
  (in the frame lane) or the arrows (16 px, Shift 64) resize it; the size is at least its level's least (`MinGroupSize`
  across, `MinPaneSize` down a column) and at most what leaves the main area `MinMainSize` (240) beside the rail; a
  narrower shell, or a stored size, gives way the same (the columns on the path from the root to the main area: the side
  columns, folded ones too, and a group beside the main area while a view of it shows; the largest first), and what gave
  way comes back as the shell widens (and is what `save` writes); the person's resize is the size from then on. Why: a
  moment's narrow width (a page still laying out) left a panel at its least size for good. **A band's resize bar**
  (`[data-band-resize]`, on its inner edge) is a splitter of its own (§2.1, Bands): the same drag and arrows, from
  `MinBandSize` up to its cap (`bands.capOf`), the kept size its band's; a double-click fits it again (`bands.fit`).
- **The crowded rule** (`crowded.ts`, in the one write path: `RegionSizing`): when even the least sizes of the columns
  that take their size (`MinGroupSize` each, a folded left column its edge, the rail) leave the main area under
  `MinMainSize`, the side column opened last folds (its edge or the rail shows its views' buttons); one that opened in
  the same write is kept while another can fold (the person unfolding a column while crowded folds the one opened before
  it), and a column that does not fold (a group beside the main area) is passed for the next; one the app rested takes
  no room. Never while one column alone takes its size (narrower is compact's, §3.7), and only in the desktop mode
  (`mode` `desktop`: not compact, below `compactWidth`, nor embedded). **Whose fold**: caused by the person's own act (a
  third column opened at a crowded width), the person's (`by: 'person'`), part of that act's one undo step, unfolded by
  hand only; caused by anything else (a narrower shell, `setWidth`; an app's write), the shell's: a rest (`by: 'part'`)
  that adds no undo step, is never saved (`save` and the undo steps keep the column open: `RegionSizing.persisted`) and
  unfolds by itself once the width gives it room again, as a rested part wakes (§2, Folds). Why fold rather than
  squeeze: under its least a column cuts what it shows, and under `MinMainSize` the content is no longer the
  centrepiece. Why the shell's own fold: a moment's narrow width (a page still laying out) must not fold a panel for
  good.
- **A splitter's double-click fits its node to its content** (`ShellModel.fit`): a view of it that fits itself
  (`setFitter`: an app's band, back to what its content wants) does it; else the node takes the size the view measures
  (`fitSize`, `fit.ts`: the node put at its least for one read, plus the most anything in it is cut by along the axis: a
  side panel wide enough for its labels, never narrower than `DefaultColumnSize`: a form there reflows rather than
  cuts), clamped as a resize.

### 3.4 Windows

- A window (`WindowView`) floats over the main area, never over a docked group: a raised surface with an edge and a
  float shadow, a 32 px header (its title, or tabs when it holds several views), `role="dialog"`, `aria-modal="false"`.
- Its header drags it (not from a button, tab or field), its right edge, bottom edge and corner resize it, both in the
  frame lane, the release's place committed through it too; it stays clamped in the main area (§2). A window whose views
  the person may move is dragged by the drag (§3.10, docking L4): it follows the pointer (the press's offset kept)
  across groups and edges, the guides shown; only a drop on a guide docks it (its preview while on it), a drop elsewhere
  leaves it there, Escape puts it back. It moves by a transform while the drag lasts (`DockWindowMove`,
  `--msui-dock-wx/wy`), the layout written once at the drop: one undo step, no layout write a frame (0 B warm,
  `dock-drag.quick.ts`). Why: a window's way to its place crosses the areas a view's drag docks on, and docked as soon
  as it touched one (gate 0b). A press or focus in it raises it; the windows' nodes keep a stable order (by id), so a
  raise moves none (moving one would drop the focus in it): the stack is each window's `z-index`. A window none of whose
  views can show is hidden. The windows' layer is over everything the region draws (its hairlines, splitters and pane
  marks: a band's divider never over a window) and under a card, a maximized pane and a page. Why: a window floats over
  the work, a card or a page is the work.
- ✕ or Escape (with the focus in it) closes its views (`close`, §2); a press outside does not. Why: a window is kept
  beside the work, not dismissed by it.
- Its menu: Dock, Move with the keyboard, Resize with the keyboard (arrows by `WindowKeyStep` 8 px, Shift
  `WindowKeyStepLarge` 32; Enter or Escape ends, as does a press in the window or the focus leaving it; a field's arrows
  stay the field's; outlined meanwhile, and a hint, `ShellLabels.adjustHint`, in a status region (implicitly polite)
  present before its text, says the keys), Reset position (centered at its default size), Move to › (every place,
  §3.10), Move to another window, then the layout rows (§3.1).

### 3.5 Tooltips

- The shell installs one tooltip layer over itself (`installTooltips`, the `tooltips` prop, default on), so the app's
  views and extensions' get tooltips without installing their own; once in the document, also on the closest
  `.msui-root` around it, where its menus open (`menuRoot`): a menu row's tip (a greyed row's reason) shows. A layer
  inside another answers the pointer and the focus in it, the outer one leaves them: one tip, the nearest layer's. Why:
  a menu opened outside the shell had no layer, and an app's own layer around the shell would show a second tip.
- **A tip is whole**: a title wraps at the tip's width (240 px), never cut by an ellipsis; a short one stays one line;
  a long word breaks; never past the window's height. Why: a title that explains (why a state is so, a greyed row's
  reason) is read whole or not at all.
- Its docked groups, windows, card and sheet are tooltip edges (`data-tip-edge`): a row's card (`ViewRow`,
  `data-tip-row`) goes outside the view it is in, on the side with room (a docked group's: toward the main area), never
  over the view; with no room on either side, none. A row's card shows from a pointer over its text or the keyboard's
  focus on the row.
- **Tooltip groups** (ux-principles §6): a tip waits `ShowDelayMs` for the first anchor of a group; while it is shown,
  or within `GroupGraceMs` (300 ms) of its hiding, the next anchor **of the same group** shows at once. Another group's,
  or one with none, waits (and ends the tip shown). A group is the nearest ancestor with `data-tip-group`
  (`data-tip-group="none"` opts a container out), else an implicit one: `role` toolbar, menu, menubar, listbox, tree,
  tablist, grid or list, and `ul`/`ol`. The keyboard's focus always shows at once. Why: scanning a toolbar or a list
  reads tip after tip; an instant tip on an unrelated part the pointer only crosses is noise.

### 3.6 Layers

- **Card** (`home: 'card'`): for a short task an app wants over its panels (a panel opened from another docks instead:
  `onDemand`, §2); one at a time, in the right column's place (its width, the rail beside it; with no column, 340 px at
  the right edge), full height, over the docked groups. Closes on its ✕, Escape, a press outside (not a `persistent`
  one), opening a page, or showing a docked view. Its own width (`cardWidth`, px; `card-width.ts`): at least the
  column's, at most half the shell's measured width (`ShellModel.width`), computed in the model (no container query);
  none, the column's. The groups it covers are inert and paused while it is open. Opened from the keyboard, its first
  control gets the focus; else the card itself (§4).
- **Back in a card** (`OpenLayer.back`, `backTarget`, `back()`, the `view.back` command): a card opened while another is
  open remembers it, its anchor dropped (it may leave the page); a card already in the chain cuts the chain there (it
  never grows past the cards a person went through; shown again, a card keeps the one it came from). Its title bar shows
  Back (‹) before the title while a target remains (the first card in the chain still registered), named
  `labels.back(title)` by it (that view's title while it is not shown); a press opens it again in its place, a step at a
  time. ✕, Escape, a press outside and a docked `show` close the cards, the chain with them. **No key of the shell's**:
  Back is `view.back` in `shellCommands` (effect `view`; refused with `labels.noBack` without a target), so a host binds
  a key through its keymap (the Cards story: Alt+←), and a text field keeps its Alt chords (word moves; `keymap` §6.1);
  the designs give Alt+← to `camera.back` and the crop box too. Why: a short task opened from another (Export's canvas
  settings) returns to it, not to the panel; every card's Back looks the same, and its key is the host's.
- **Page** (`home: 'page'`): opaque over the main area (`role="region"`), its own header; Escape or ✕ close it; opening
  it closes the card. What it covers (the app's main view, the windows) is inert, the windows paused.
- **Modal** (`home: 'modal'`): centered over the whole shell on a scrim, at most 480 px wide, `role="dialog"`,
  `aria-modal="true"`; Tab stays in it (`trapTab`), the rest of the shell is `inert` (its layout wrapper, whatever is in
  it as it changes); Escape or ✕ close it. For a confirmation or a short task. Every layer closes by `close(ref)`.
- **Busy** (`busy` prop, a `ShellBusy`): a scrim and one card holding the app (`role="alertdialog"`): the current
  value's label, a progress bar (indeterminate without `progress`), Cancel while the current value has `cancel`
  (pressed, that one's). Why: the card says one task; its Cancel must stop what it says, not the first task's. The rest
  of the shell is inert; the focus goes to it (Cancel, else the card), stays in it, and goes back when it ends. The
  scrim covers the shell, the card is centred on the main area (measured, again as it resizes). Why: the task draws
  there (a video's frames), and the panel that started it (Export's form) stays in sight beside it. The overlay is a
  compositing layer of its own (`will-change: transform`). Why: a GPU canvas under it (the stage's, drawing each frame
  of a video) is composited as its own layer, and the scrim and the card painted with the page went under it, the scene
  over the card.
- **File drop** (`onDropFiles`): files dragged over the shell show one overlay (`labels.dropFiles`, and `dropFormats`
  under it: what can be dropped); the cursor says copy; dropped, they go to `onDropFiles`, unless a view under the drop
  took it (prevented its default). Without it, no overlay and no handling.
- **No status slot**: the main area's chrome (status, chips, its toolbar) is the stage's (`stage/`), placed in the main
  area by the app.

### 3.7 Compact and embedded

- **Compact**: the tree is not rendered; the main area sits over a bottom sheet (`min(45cqh, 420px)`) and a bar of 44 px
  buttons (a touch target; icon and label). The sheet shows the card, else the view picked last (from the bar or More,
  by a `show`, a window opened or raised: a window is a card here); a bar button picked again closes the sheet; its ✕
  closes the card or the window, or the sheet. Every `show` of a docked or window view picks it, also one that changes
  no layout (a view already active in an open group: `ShellModel.lastShow`, a new value per call); a pane's picks
  nothing. A view whose group is folded (the app's `rest`, a fold, its column's head folded) leaves the sheet, and is
  back when the group wakes. Why: the sheet followed the layout's open views only, so a show of an open one picked
  nothing, and the app could not put the sheet away. The bar holds the `compactBar` views docked beside the main area; the
  rest are under More. The main area's region and bands stay as they are: their views are never in the sheet (a body is
  in one frame; taken into the sheet, its pane would be blank). No windows layer. The rail hidden (`toggleRail(false)`,
  an app's "hide the controls") hides the sheet and its bar too (the sheet's view paused, out of sight; the focus in it
  goes to the toggle that brings them back, dom §7), and the rail's toggle in the main area's corner brings them back:
  hidden controls are hidden at any width.
- **Embedded**: the desktop layout with the rail starting hidden and windows at 0.8 of their size; it does not switch to
  compact.
- **The mode** is `ShellOptions.mode` (`auto`: compact below `compactWidth`), then a person's (`setModeOption`,
  `modeOption`: an app's layout menu, v5's controls display); not saved.

### 3.8 Motion

On the motion vocabulary (styles §7.1), none at the first render, none under reduced motion (every duration 0):

- A view replacing another in a group, a window or the sheet shows at once, never fading in. Why: the old view goes at
  once (its body is kept, not left behind), so a fade showed the empty frame through the new one, and stayed part-way
  whenever the frames were held (an app's large load: its first draw holds them a second or more, the panel read as
  dimmed).
- A docked group that opens slides in from the rail's side (`side`); one that folds plays it back (`Motion.close`)
  before its node hides. The main area takes or gives the room when the slide ends.
- A card slides in (`side`) and back out; a page, a modal and the busy overlay fade; the rail slides in when shown.
- A window opened after the first render floats in, rising a unit (`msui-float-in`).

### 3.9 Expand and Fullscreen

- **Expand** (`ShellModel.expanded`, `toggleExpanded(on?)`; `view.expand`): the shell's presentation, global: its own
  chrome steps away (the rail, the docked column, the windows: hidden, inert, each window's frame paused) and the main
  area takes the shell, showing what it shows (every pane, or the maximized one); a card, page or modal still opens over
  it. Escape steps back (after anything inside took the key): a view over the content off (§2.1, Placements), out of
  Expand, then out of a maximized pane; showing a docked view or a window leaves it too. What is open, not the layout:
  not saved. Why separate from maximize (§2.1): one pane alone is the layout's about a pane, the shell's chrome away is
  the shell's about itself; an app wanting both from one button calls both.
- **How far** (`ShellView`'s `fill`): `shell` (default: the main area takes the shell's box) or `page` (the shell over
  the page while expanded, `position: fixed`, nothing changed on the page: a viewer embedded in a page).
- **Fullscreen** (`fullscreen`, `fullscreenRequest`, `fullscreenAvailable`, `requestFullscreen`; `view.fullscreen`): the
  model asks, the view does it on the shell's root and writes back what the browser did (its own Esc too). Where it
  cannot be (no Fullscreen API, an iframe that does not allow it) `fullscreenAvailable` says why, the command is greyed
  with it and asking does nothing. Headless: unavailable.
- **Commands** (`shellCommands(shell, category?)`, `shell-commands.ts`): `view.expand`, `view.fullscreen`,
  `view.toggle-rail`, `view.show` (a view by its `ref`: a hidden one put back, a folded one unfolded; an unknown ref
  refused), `view.move` (params `ref`, default the active pane, and `to`, a place in the words Move to lists (made
  unique: "Above Notes (2)") or its id (its target's: group and side), matched without regard to case; presets, so a row
  in the palette per place of the active pane; the person's `move`, refused while locked, `noSuchPlace` for an unknown
  one; `undoable: true`; a run with no origin is the app's: its places are judged by the view's `moves` only; it reports
  its message itself, the frame announces nothing more; the places are read from the frame, so it needs one),
  `view.reset-layout`, `view.reset-location` (param `ref`, default the active pane), `view.layouts` (param `id`; a
  preset, so a row in the palette, per layout, titled by its label), `view.undo-layout` (`mod+alt+z`; refused when there
  is nothing to undo) (and §2.1's pane commands), titled and answered in `shell.labels` (§6); the app registers them
  with its command manager. The three that write a layout answer `undoable: true` when they did and `changed: false`
  with the reason (locked, not movable, at its place, already so) when not. The layout commands (`view.reset-layout`,
  `view.reset-location`, `view.layouts`, `view.grid-panes`, `view.undo-layout`) run by the person (`origin: 'person'`:
  the command manager passes it on the menu's, the palette's and the keys' paths) are the person's operations (§2,
  chosen views), refused while the layout is locked; run with no origin they are the app's, which the lock does not
  govern (undo is the person's only: refused while locked either way). Every person-facing operation of the shell is a
  model method; these are the ones a person asks for by name.

### 3.10 The drag

Every move of a view as one drag onto a target (docking L3, L4); the drop is one `move` (`moveGroup` for a group) of the
person's.

- **Pointer events** (in the frame lane: a move offers a tick, the frame runs the hit test and the overlay's writes
  once), never HTML5 drag and drop (a file drop, §3.6, is never confused with it). One listener on the document
  (capture), mounted with the desktop layout (`DockDrag`; compact has no drag). **The drag loads on first use**
  (`dock-load.ts`): `DockDrag` keeps only what a press needs before the slop (the pointer listener, the slop and
  long-press timing, the locked and fixed checks, the swallowed click and `contextmenu`, the status); the targets, the
  boxes read, the overlay and its CSS, the hover folds and the drop (`dock-session.tsx`) load by `import()`, started at
  the first press on a drag source (any button, a header's buttons, a keyboard focus on a tab or button) and at Move
  to's first read, so the chunk is here by the slop. It also loads when the browser is idle after the mount
  (`requestIdleCallback`, else a `DockIdleMs` timer), so it is there before a menu or the palette needs it. A drag that
  passes the slop before it arrives waits for it, the pointer's last place kept (a release too: the drop follows the
  start), and Escape cancels it as it cancels a drag on. Why: about 26 kB (minified) the shell view's first load never
  needs; `_measure/sizes.mjs` counts the shell view's first chunks (its bound) and lists the drag's chunk apart. The
  session is made when the chunk is here (in the view's scope), at once when it already is. A press moves `DragSlopPx`
  (4) before a drag starts, so a click stays a click; on touch a long press (`DragLongPressMs`, 500, a move past 10 px
  before it a scroll). The click after a drop, or after a drag cancelled while still down, is the drag's. While a long
  press can start a drag (`data-msui-drags` on the shell: desktop, not locked) a rail button, an edge button and a
  header take no pan (`touch-action: none`); a tab takes `pan-x`, so a scrolling strip scrolls under a swipe before the
  long press, and a drag once started takes the touch's moves (`touchmove` prevented). Why: a tab strip must scroll on
  touch, and `touch-action` is read at the touch's start, before the long press decides. A long press on a drag source
  is the drag's alone: the `contextmenu` a touch press brings (Android, near 500 ms) is swallowed while it is pending or
  the drag is live (a view's menu stays on ⋯).
- **The targets** (`dockTargets(layout, dragged, boxes, context)`, pure): from the layout and one box per group, pane,
  tab strip, the rail and the shell, read once at the drag's start (`dockBoxes`), each a `DockZone` (`target`, `guide?`,
  `hit`, `preview`, `label`, `refused?` and its `reason`): each group's compass (four splits and the join; a window's
  splits refused), the content's compass (four `region` sides; its centre per **Over and In place**, below; for a view's
  drag, its outer guide at each edge a band, `{ kind: 'band', edge }`, one step past the side's guide, a guide only, no
  area, its preview a strip along that edge of the content, `DefaultBandSize` under the cap, "Band at the top"; an edge
  the view may not lie at greyed with its reason, `notAtEdge`, from `DockContext.bandRefusal`: §2.1, Bands), the three
  edge guides (the left, the right beside the rail, the bottom; their bands 32 px along the shell's edge, the right one
  under the rail's buttons), each tab strip's carets, the rail's carets between its view buttons (its head's and its
  strip's) and its slot under the last of them (the rail's words: "Into the rail, at the end", its column folded or
  not). A target the rules refuse is a zone with its reason (`moveTarget` asked once a zone at the start: `cannotMove`,
  `standsAlone`, `layoutLocked`, and `tooSmall`: a group under `MinGroupSize` along a split, or under 48 px wide, offers
  no split); a caret that changes nothing is not offered; a refused guide takes no area, an edge band keeps its own.
  **The guides keep clear of the stage's chrome** (`dock-clear.ts`, `DockBoxes.avoid`): the boxes of what each stage
  slot holds (`[data-stage-chrome] > *`: a tool's chip, the toolbar's buttons, the status, the corner) and of the folded
  bands' stack, read with the boxes; a compass (a content's or a group's: its zones as one cluster, the cross kept) is
  shifted the shortest way that clears them within its own area, an edge guide slides along its edge, the rail's slot
  stays; a guide no shift clears stays where it is. The shift is searched over both axes past every control it meets; it
  keeps each guide hit as a guide is (no point of it under an edge band, a tab strip, a window or another group's area,
  none on an edge guide), and a compass larger than its area spills over it, inside the shell. Boxes under a window or
  in a hidden or inert subtree are not read. Only guides move: hit areas and previews do not, and a guide is hit before
  any area. Why: a guide drawn on a control hid it and took its press (the novice pass: a guide over the stage's tool
  button at 800 px).
- **Over and In place** (`placements.drop: 'window' | 'stage'`, default `window`; `DockContext.stageDrop`,
  `stageRefusal`: `placements.refusal` under the drag's rules): for a view's drag whose drop is the stage's and whose
  placements allow either, the content's centre guide is In place (`replace`, its preview the content, "In place") and
  Over a diagonal step beside it (up and toward the end: the cross's corners are free; its preview the content inset by
  `--msui-stage-edge`, "Over the content"); the content's area away from its edges is Over's hit area (In place's when
  Over is refused or is where the view is). Their target is a `StageDrop` (`{ kind: 'place', placement }`), not a move:
  the drop is one `place` of the person's (one undo step), the view focused where it went. A refused one is greyed with
  the view's reason (`notPlaced`), and the one it has with `dockUnchanged` (a view over the content dragged by its
  handle), neither with an area. A view whose drop is `window` (the default) or that allows neither, and a group, keep
  the centre's **Window** (a window at the pointer); beside Over and In place the Window zone has no guide nor area
  (`DockZone.listed`: Move to still lists it), and Move to lists no `place` zone (its Replace and Over rows are the
  placements'). Their pictograms: the whole filled (In place), a raised frame inside (Over). Why: a view moved between
  over, beside and in place by its own grip is one gesture, not a menu each time; opt-in, so a panel dropped on the
  content's centre of an app that never asked still floats a window. A handle's menu and Move to offer the placements
  either way.
- **The hit order** (`hitZone`, allocation-free): a guide first (an edge guide and the rail's slot always, a compass's
  only over the group whose area is under the point), then an edge band (it wins over the group under it), a tab strip,
  the innermost group's edge (a quarter of its size, 24 to 80 px), its centre; a window over the docked groups; the
  content's under them. Between windows the stacking comes first, then the kind (a window's strip over its own centre
  only): the point is the topmost window's, never a lower one's strip under it. A window's drag takes guides only.
- **What shows** (`DockOverlay`, `dock.module.css`): from the start every group, the content and the rail outlined (a 1
  px dashed edge, the ink at 40 %), the edge guides and the rail's slot; over a group or the content its compass (32 px
  guides, 8 apart, each a pictogram of its result); the hit guide in the accent, the preview (the accent at 12 %, so the
  canvas shows through on a light and a dark one, a 2 px edge, a group's radius; a caret for a tab's place) and its
  label in a pill, moving in `--msui-motion-fast` (none under reduced motion); a ghost of the tab at the pointer. The
  pill never covers a guide that shows: at its preview's top, else moved past the guides in its way (down inside the
  preview, else up). Over the main area holding the stage, a guide takes the canvas's ink (the stage's chrome
  `data-msui-theme`, stage §2), not over a view in it (a pane, a window). A refused target: its guide greyed, `no-drop`,
  its reason in a quiet pill, no preview. The overlay takes the pointer for the drag (nothing under it hovers). Nothing
  in the layout moves before the drop: the main area is never resized mid-drag. The overlay's parts are made once, the
  guides once a drag; a frame writes the ghost's transform and, when the target changes, the guides, the preview and the
  pill (0 B warm, `dock-drag.quick.ts`).
- **Drop**: the target's move, the person's (one undo step); the view active and focused in its group (its tab, its rail
  button, its frame's first control); the status says where (`labels.moved(title, where)`, polite). Outside every
  target, a window at the pointer (`ShellOptions.dropOutside`: `float`, default; `cancel`), a zone as any other: refused
  where the content's Window is (a view that may not float, a group with one), greyed with its reason, no preview. A
  refused drop moves nothing and says why.
- **Cancel**: Escape, a press of another button (a move whose `buttons` gained one: a mouse sends no second
  `pointerdown`; the `contextmenu` after it swallowed, no menu) or finger, `pointercancel`, the window's blur, the
  pointer leaving the window; nothing moved (`labels.moveCancelled`).
- **Changes under a drag**: the drag watches the registry and the layout. The dragged view (or group) gone cancels it,
  said; anyone else's layout change reads the boxes and targets again (so no drop goes to a place that is gone). A drop
  is never silent: moved, refused with its reason (`unchanged`: `layoutUnchanged`; a place gone: `dockNowhere`), or
  `moveCancelled`.
- **Move to** (`move-to.ts`, docking L5, §4): the drag's zones with no pointer. `dockPlaces` (`dock-read.ts`) reads the
  boxes and makes the zones for a view, the one source of places for the drag and the list (never a second list);
  `DockDrag` registers a `MoveToHost` with its shell (`registerMoveTo`: `read(ref)` the places, their preview,
  `pending()` while the drag's chunk loads, `moved` the status and the focus). The places are read by the drag's chunk:
  `read` is none until it arrived and starts its load . A menu built meanwhile still has its "Move to ›" row
  (`moveToMenu` by `pending()`: a placeholder submenu, read again once the chunk arrived); the palette's `view.move`
  lists its presets again then (`CommandDefinition.presetsChanged`, `moveToReady`) and runs after it (`moveToPending`),
  so `viewMenu` stays a function of the shell; none where no frame shows (compact, headless). A folded group (no box) is
  listed too (Join X, Beside X ›: `DockGroupBox.unboxed`, `DockZone.unboxed`), without a preview; the move unfolds it.
  The band edges are rows of their own after Beside the content (an edge refused greyed with its reason; the band's own
  edge, unchanged, not listed). Its preview is the drag's overlay made `quiet` (`DockOverlayOptions.quiet`: no outlines,
  guides or ghost, the pointer the menu's) and `DockOverlay.preview(zone)`; a refused row shows none.
- **Folded parts** (`DockFolds`, docking L4): rested on for `DockHoverMs` (500 ms), a folded header, the left edge
  strip's group, the folded bottom's button (in the rail's foot or its handle), or the rail while its group is folded,
  unfolds through `unfold` (the app's call, no undo step) so its groups take drops, the boxes and targets read again
  once; the pointer leaving it (its group, or its edge container when its column unfolded; and where it was rested on),
  or the drag ending without a drop into it, folds it again as found: the same groups, the person's fold by `fold`, the
  part's by `rest`. Why: a hover must not turn the part's fold into the person's (it would not wake again). The first
  unfold opens the person's step (`layoutStep`) and the drop's move closes it: undoing a drop into an unfolded part puts
  the view and the fold back; folded back with no drop, no step.

## 4. Keyboard and accessibility

- **Where the focus goes when a layer opens** (`focusInitial`, WAI-ARIA dialog): a modal focuses the first control of
  its content (a confirmation lists its least destructive action first), never its header's ✕ (the next Enter would
  close it); a card opened from the keyboard likewise, one opened by a press focuses itself (no ring); a page focuses
  itself. Closed, the focus goes back to what opened it.

- **Roles**: the root `application` (`aria-roledescription` `labels.workspaceRole`, named `labels.workspace`); the main
  area a `region` ("Main area"); a view a `section` labelled by its `h2` title (or by `aria-label` when tabs replace
  it); the rail a `nav` whose view sections are vertical `tablist`s and whose item sections are `group`s; a group's or a
  window's tabs a `tablist` of `tab`s; splitters `separator`s; a window a non-modal `dialog` (named by its pane's title,
  as it changes); the modal a modal `dialog`; busy an `alertdialog` with a `progressbar`; `ViewToolbar` a `toolbar`;
  `ViewError` an `alert`.
- **Roving focus**: the rail (vertical) and each tab row (horizontal) are one Tab stop, the arrows between their buttons
  (`rovingFocus`). The rail's stop is its selected view's button (More when the button is under it), else its first; it
  follows the selection and goes back to it when the focus leaves the rail (`resetOnLeave`). Why: Tab into the rail
  landed on Home with another view shown.
- **F6 / Shift+F6** (on the root) cycle the regions that show: the main area, each docked group, the rail, each window,
  the card, the compact bar; the focus goes to a region's first focusable (the main area itself). The shell marks its
  own (`data-msui-region`, under its root's `data-msui-shell`): not found by a label (translated) or a tag (an app's
  `nav` in a view), nor in a shell nested in a view.
- **Ids**: an element id the shell makes starts with its model's `uid` and encodes a ref one to one (`idPart`): two
  shells on a page, or refs `a#b` and `a_b`, never share one.
- **Escape** goes through `dismissable` (`components/popover/dismiss.ts`): one layer per press, the innermost (last
  opened) first: a menu or list, then a window's keyboard adjust, the window (only from inside it), the card, the page,
  the modal. **The dismissal rule**, every overlay's (a popover, a menu, a select's list, a toolbar's menu, a context
  menu, a card): Escape closes the topmost wherever the focus is in its own UI (its `.msui-root` or shadow host; with
  the focus on nothing, the UI under the pointer: EC-240, only the focused viewer reacts; a host page's key is not its),
  but not in a text field, mid-composition, or on a surface it was not opened from (a window, another dialog, a native
  `<dialog>`, another floating layer: found along the composed path); a search field with text has the Escape first (it
  claims it, `data-msui-escape`: emptied, then the next Escape closes the overlay); a press outside it and its anchor
  closes it; closed from the keyboard with the focus in it, the focus goes back to its anchor (`refocus`, default the
  anchor). Why: a menu opened on hover or a popover tabbed out of must close as one opened by a click does, and its
  caller should not have to place the focus. A focused view that uses Escape itself (a box being drawn, a field
  mid-edit) claims it by marking its element `data-msui-escape="own"` while it does: no layer takes it then, the next
  Escape (the mark gone) closes the layer. Why: the innermost thing is the view's, not the card it is in.
- **The Escape ladder** (`escapeLadder(root, rungs, { unfocused?, listen? })`, `commands/escape.ts`): after the
  dismissal rule and a field's own Escape (an Escape default-prevented or claimed with `data-msui-escape="own"` is not
  the ladder's), one Escape runs the first active rung of the app's order (`EscapeRung`: `id`, `title?`, `active()`,
  `run()`) and stops; none active, the key goes on. `ladder.say` names the rung run for the status (`ran` its id). The
  rungs are the app's (a draft, a tool, a view over the content, the selection); the shell gives `overRung(shell)`,
  which an app places in its order. The shell's own ladder: the view over the content, then Expand, then a maximized
  pane; it listens through `on` (`listen`), so a paused shell hears nothing. **With the focus on nothing** (the target
  the body), an `unfocused` ladder hears Escape at the window (after every listener of the document) only when its root
  is the one last used: the last press or focus on the page was inside it, and nothing outside every such root was
  pressed or focused since (a press or focus on the host page clears it; keyboard only, before any use, none); then only
  an `unfocused` first active rung runs. A press where the ladder `leaves` the body's keys gives them away (the shell:
  the stage's canvas, `data-msui-stage-canvas`, whose app reads them, a tool's Escape first). Why: a control removed
  under the focus leaves it on the body and what is over the content must still go, but a host page's Escape is never a
  shell's, and two shells never both take it.
- **Back** in a card: no key of the shell's; the host binds `view.back` (§3.6).
- **Menus from the keyboard**: a rail button's menu by Shift+F10 or the menu key; a view's layout menu by its ⋯ button
  (`aria-haspopup="menu"`).
- **Move to ›** (docking L5; the drag's keyboard way): in every view menu (⋯, a tab's or a rail button's context menu or
  Shift+F10, a lone view's header) and `view.move`. Its rows, from the drag's zones read when the menu opens, in the
  drag's words: the shell's edges ("New group in the left column" when the column is there, "New column at the left"
  when not; "Join the bottom group" onto its one group, "New group in the bottom" beside several, "New group at the
  bottom" when none), the rail ("Into the rail, at the end"), each group (Join Notes; Beside Notes › its splits; Out of
  its group › for the view's own group when it holds others), Beside the content › its sides (each a `place`: §2.1,
  Placements), Replace the content, Over the content, Window. A place a rule forbids is greyed with its reason
  (`cannotMove`, `standsAlone`, a group too small; every refused zone has one, in the row and the drag's pill), one that
  changes nothing is not listed; none for a view the person may not move (a fixed one); while locked, the menu's one
  greyed `layoutLocked` row stands for them. The arrows move between rows, → or Enter opens a submenu, ← or Escape
  closes it; the row the pointer or the keys rest on shows the drag's preview and label (the menu's `onActive`, which
  returns what ends the preview: the next row, the menu closing); a click or Enter moves the view (the person's, one
  undo step; the status says where, the view focused), Escape closes with nothing moved and no preview left. Why: a drag
  has no keyboard way, and a list says every place in words (WCAG 2.5.7).
- **Focus return**: closing a card, page or modal returns the focus to where it was (`rememberFocus`, else the anchor it
  was opened from); closing a window returns it to the main area.

## 5. What is the app's

The main area's content and its toolbar (its corner is kept clear only by the rail toggle), the status and the log (the
status slot; a log is a view), Home and every other view, the rail items, the commands that call the operations, where
the layout is stored, and whether a session restores it.

## 6. Labels

Every word the shell shows or says (its chrome, its menus, its commands, the fullscreen reasons, the rail's sections:
`railViews`, `railTools`, never their internal names) is in `ShellLabels`; `DefaultShellLabels` is English. Strings, or
functions for those with a title in them (`close(title)`, `moveToWindow(title)`). The app passes `ShellOptions.labels`
(a `Partial`), merged once in the model (`shell.labels`, frozen), so the view, `viewMenu` / `paneMenu` / `railMenu` and
`shellCommands` read the same words, headless too. A view's own words are the view's. Search aliases of the commands
stay English. Why: the shell is a base library; an app in another language replaces its words without forking it. Every
key is named here (`shell-model.test.ts` checks it), by what it says:

- **Chrome**: `workspace`, `workspaceRole`, `mainArea`, `mainTitle`, `resize`, `rail`, `railViews`, `railTools`, `more`,
  `hideViews`, `showViews`, `window`, `cancel`, `compactBar`, `dropFiles`, `close(title)`, `layoutMenu(title)`,
  `back(title)`, `loadFailed(what)`, `retry` (a lazy view that could not load), `fullscreenUnavailable`,
  `fullscreenNoApi`, `fullscreenNotAllowed`.
- **Folds**: `foldedViews` (the left edge's toolbar), `foldGroup(title)`, `unfoldGroup(title)`, `fold` (⋯'s row),
  `badged(title, count)`, `changed(name)` (a changed view's mark, §3.2).
- **The menus** (`viewMenu`, `paneMenu`, `railMenu`): `dock`, `moveWithKeyboard`, `resizeWithKeyboard`,
  `adjustHint(how)` (a window's hint while it moves by keys), `resetPosition`, `float`, `splitBelow`, `splitRight`,
  `moveUp`, `moveDown`, `dockRight`, `moveToWindow(title)`, `hide`, `removeFromLayout`, `putBack(title)`,
  `hiddenMessage(title)`, `putBackMenu`, `hideRail`, `maximize`, `showEveryPane`, `arrangeGrid`, `closePane`; the layout
  rows (D2, D11): `resetLocation`, `layoutsMenu`, `resetLayout`; Move to (docking L5): `moveTo`, `moveBeside(title)`
  ("Beside Notes"), `moveOutOfGroup`, `moveBesideContent`.
- **Placements** (§2.1): a row each, `placeReplace`, `placeBeside(side)`, `placeOver`, `placeOff`; a side a view does
  not take, `notAtSide(title, side)`; a view's toolbar item's menu button, `placeView(title)`; the over view's item's ✕,
  `closeOver(title)`; a grid given views its shape does not take, `gridViews(shape, n)`; the command, `placeViewTitle`,
  `placedMessage(title, where)`; a band (§2.1, Bands), its row `placeBand(edge)` ("Band at the top"), an edge a view
  does not take `notAtEdge(title, edge)`, its menu's `bandOver`, `bandPush`, `bandEdge(edge)`, `bandNearer`, its fold's
  `foldBand(title)` and `unfoldBand(title)`, its resize bar's `resizeBand(title)`, its header's menu of its edge's bands
  `bandsAt(edge)` ("Bands at the top"; its close `close(title)`); linked panes (`PaneLinks`), the pane menu's
  `linkMenu`, `linkWith(title)`, `unlink`, the mark's `linkedWith(titles)`.
- **Why a move or a close is refused**: `cannotMove(title)`, `standsAlone(title)`, `layoutLocked`,
  `cannotRemove(title)`.
- **The commands** (`shellCommands`): `commandCategory`, then each one's title and what it says back: `backTitle`,
  `noBack`; `expandTitle`, `expandedMessage`, `notExpandedMessage`; `fullscreenTitle`; `toggleRailTitle`,
  `viewsShownMessage`, `viewsHiddenMessage`; `maximizePaneTitle`, `paneOptions` (a pane's label's button),
  `maximizedMessage`, `allPanesMessage`, `onePane`; `gridTitle`, `gridMessage`; `closePaneTitle`, `nothingToClose`,
  `paneClosedMessage`; `showViewTitle`; `resetLayoutTitle`, `layoutResetMessage`; `resetLocationTitle`,
  `locationResetMessage(title)`, `atHome(title)`, `noSuchView`; `layoutsTitle`, `layoutAppliedMessage(label)`,
  `noSuchLayout` (a named layout's own label is the app's), `layoutUnchanged`; `undoLayout`, `layoutUndoneMessage`,
  `nothingToUndo`; `moveViewTitle`, `noSuchPlace`.
- **The drag's targets** (§3.10; Move to's rows are the same words): `dockSplit`, `dockJoin`, `dockJoinBefore`,
  `dockRail`, `dockRailBefore`, `dockEdge`, `dockContent`, `dockWindow` (In place and Over take `placeReplace`,
  `placeOver`: one name a placement); a dragged group `dockGroup` ("Files and 2 more"); `dockTooSmall`,
  `dockUnchanged(title)`, `dockNoSplit` (a refused zone's reasons beside `cannotMove`, `standsAlone`, `layoutLocked`:
  every refused zone carries one); and what a drop says: `moved`, `windowMoved`, `moveCancelled`, `dockNowhere`.

## 7. Configuration

| Item                           | Default                                         | Why                                                                             | Alternatives                                               |
| ------------------------------ | ----------------------------------------------- | ------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| `ShellOptions.moves`           | `chosen` (views with `ShellViewDef.moves` move) | an app's frame is its own design; the views a person arranges opt in            | `all`: every view                                          |
| `ShellViewDef.moves`           | none (fixed under `chosen`)                     | where a view may go is the app's, said once                                     | `true`; `float`, `region`, `docked`, `join` false; `homes` |
| `ShellOptions.locked`          | off (`ShellModel.locked`, a state)              | arranging is the person's                                                       | on: kiosk, embedded                                        |
| `ShellOptions.sizes`           | left and right 340 px, bottom 180 px            | a column wide enough for a form; a bottom group a few rows high                 | any px, clamped by `MinMainSize`                           |
| `ShellOptions.layoutUndoDepth` | 20                                              | a session's mistakes                                                            | any count, 0 none                                          |
| `ShellOptions.layouts`         | none (the shell's own default)                  | the app's arrangements are its own; the first is what a reset returns to        | a list of `{ id, label, layout }`                          |
| `ShellOptions.bottomFold`      | `rail` (the handle when no rail shows)          | every folded thing on the rail, nothing over the main area                      | `handle`                                                   |
| `ShellViewDef.removable`       | removable (unset)                               | the app says which views are its fixed frame; the person's ✕ never removes them | `false`: no ✕, no Remove row, `close` refused              |
| `ShellOptions.dropOutside`     | `float` (a window at the pointer)               | a drop is never lost                                                            | `cancel`                                                   |
| `ShellOptions.docking`         | `beside`                                        | no app changes until it asks                                                    | `over`: the main area under the docked parts (§2.1)        |
| `ShellOptions.focusOnPress`    | on in `over`, off in `beside`                   | keys reach the content after a click on it                                      | on, off                                                    |
| `--msui-shell-edge`            | 28 px                                           | an icon button and its inset                                                    | (styles §8.1)                                              |
| `ShellViewDef.placements`      | none (every placement, every side)              | where a view may sit on the stage is the app's, with its reason                 | `sides`; `refuse` a placement with a reason (a state)      |
| `beside`'s share               | 40 % of the free rectangle along its side       | the content keeps the larger part                                               | `region.size`: px, a share (`'40%'`), one or one a side    |
| `--msui-stage-edge` (`over`)   | 8 px                                            | the view over the content reads as over it, its edge clear                      | any length                                                 |
| `--msui-stage-over-dim`        | 0.6                                             | the content stays readable under a view over it                                 | 0..1                                                       |
| placement motion               | cut, fade, slide                                | styles §7.1's vocabulary                                                        | reduced: a fade at most                                    |
