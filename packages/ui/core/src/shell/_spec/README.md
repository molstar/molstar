# Mol\* UI shell: the specification

`@molstar/ui/shell` (`packages/ui/core/src/shell/`): a generic app shell. The app gives it a main view and views; the
shell docks them around the main area, floats them as windows, or shows them in a layer over it. This spec is the
behaviour and its reasons; how a view's content is laid out is the foundations' (`styles §8`). Code comments cite its
sections (`shell §2`). The code is the truth for how.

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
| `../contribution-order.ts`            | `ordered`, `overridden`: an id list with a rest marker, overrides by id (§2, Contributions)                                                                                                            |
| `shell-model.ts`                      | `ShellModel`: the layout, navigation, persistence, composing the collaborators below (§2)                                                                                                              |
| `shell-moves.ts`                      | `ShellMoves`, `dockTarget`: the moves, the close rule, a view shown (§2)                                                                                                                               |
| `holds.ts`                            | `Holds`: what holds change of a layout value and what they give back, by parts (§2, Holds)                                                                                                             |
| `shell-holds.ts`                      | `ShellHolds`: an app's holds on the layout, one a name, released with their owner (§2, Holds)                                                                                                          |
| `layout-changes.ts`                   | `LayoutChanges`: who changes the layout, told once an act (§2, Who did it)                                                                                                                             |
| `shell-part.ts`                       | `ShellPart`, `PartHost`, `PartModel`: what a part is given and does; `ShellParts`, the parts of one shell (§2.2)                                                                                       |
| `standard-parts.ts`                   | `standardParts()`: every part of the shell's own (§2.2)                                                                                                                                                |
| `part-insets.ts`                      | `PartInsets`, `insetRect`: what the parts take of the content's edges (§2.2)                                                                                                                           |
| `layout-aside.ts`                     | `LayoutAside`: what a stored layout has of a part the shell is without (§2.2)                                                                                                                          |
| `windows.ts`                          | `fitWindows`, `newWindowRect`: where a window opens and stays (§2, Window geometry); the part `windows()`                                                                                              |
| `layers.ts`                           | `ShellLayers`: the card, page and modal (§3.6); the part `layers()`                                                                                                                                    |
| `compact.ts`                          | the part `compact()` (§3.7)                                                                                                                                                                            |
| `person-acts.ts`                      | `PersonActs`: the chosen views, the lock, the rules by who does an operation, the layout's undo and its steps (§2)                                                                                     |
| `shell-types.ts`                      | the model's types (`ShellViewDef`, `PanePort`, `ShowOptions` …), `viewRef`, `viewIdOf`, `keyOf` (§2, §2.1)                                                                                             |
| `shell-labels.ts`                     | `ShellLabels`, `DefaultShellLabels` (§6)                                                                                                                                                               |
| `view-registry.ts`                    | `ViewRegistry`: views, sections, rail items, which are absent (§2)                                                                                                                                     |
| `view-placement.ts`                   | `placeMissing`, `placeAtHome`: where a view goes (§2, §2.1)                                                                                                                                            |
| `region-sizes.ts`                     | pure functions on a layout: the region's and the docked sizes kept within the area, panes followed (§2.1, §3.3)                                                                                        |
| `pane-across-bar.tsx`                 | `acrossAxis`: which panes fit their content across their side; `AcrossBar`: a fitted pane's bar at its free end, the length the person keeps (§2.1)                                                    |
| `region-sizing.ts`                    | `RegionSizing`: resize, fit, the grid, the sizes a narrower shell took, the crowded rule's place (§2.1, §3.3)                                                                                          |
| `crowded.ts`                          | `CrowdedRule`, `eachColumn`, `leastWidth`: the columns beside the main area and the side column held folded when they crowd it (§3.3)                                                                  |
| `free-rect.ts`                        | `FreeRect`, `overInsets`, `freeRectOf`, `EdgeWidth`: the free rectangle, from the main area's size, the layout and what the parts take (§2.1, Docking)                                                 |
| `pane-state.ts`                       | `PaneState`: a pane's status, port, title and insets; active, hovered, focused, maximized (§2.1)                                                                                                       |
| `shell-chrome.ts`                     | `ShellChrome`: expanded, fullscreen, the width, the area, the mode (§3.7, §3.9)                                                                                                                        |
| `shell-presentation.ts`               | `ShellPresentation`: the base of `ShellModel` reading its chrome (the layers, Back, Expand, Fullscreen, the sizes, the mode)                                                                           |
| `shell-region.ts`                     | `ShellRegion`: the base of `ShellModel` over the main area's panes and the docked sizes (maximize, the active pane, a pane's status, port, title and insets, fit, resize, the grid, the widths) (§2.1) |
| `view-state.ts`                       | `ViewState`: a view's subject and section focus (§2)                                                                                                                                                   |
| `rail.ts`                             | `RailSteps`, `railEntries`, `fitRail`, `railHideIcon`: the rail's order, steps, More and Hide icon (§3.2); the part `rail()`                                                                           |
| `pane-label.tsx`                      | `PaneLabel`: a pane's label over its stage (§2.1)                                                                                                                                                      |
| `view-menu.ts`                        | `viewMenu`, `paneMenu`, `railMenu`: the layout menus (§2, §2.1, §3)                                                                                                                                    |
| `move-to.ts`                          | `moveToMenu`, `movePlaces`, `moveToZone`, `MoveToHost`: Move to ›, from the drag's zones (§3.10, §4); the part `dragging()`                                                                            |
| `placements.ts`                       | `StagePlacements`, `motionOf`, `sideOf`, `overRung`: views placed on the stage, `place` (§2.1, Placements); the part `placements()`                                                                    |
| `placement-items.ts`                  | `PlacementRows`, `placementLabel`, `placementRows`: the placements as menu rows (§2.1, Placements)                                                                                                     |
| `view-handle.ts`                      | `viewHandle`, `ViewHandleAttr`: an element the app draws as a view's handle (§2.1, A view's handle)                                                                                                    |
| `handle-menu.ts`                      | `handleMenus`: a handle's press opens its view's places, in every layout (§2.1, A view's handle)                                                                                                       |
| `bands.ts`                            | `ShellBands` (`shell.bands`), `bandGeometry`, `bandCap`: the bands' geometry, size, mode, order and folds (§2.1, Bands); the part `bands()`                                                            |
| `band-view.tsx`                       | `BandsLayer`, `bandMenu`, `followBands`: the bands drawn, their resize bar, end, menu and folded stack (§2.1, Bands)                                                                                   |
| `view-frame.tsx`                      | `ViewFrame`, `ViewHost`, `lazyView`, `viewBody` (what a view is composed of: `components/view/`, `styles §8.5`)                                                                                        |
| `section-list.tsx`                    | `SectionList`: a slot's sections as `Expandable`s (§2)                                                                                                                                                 |
| `shell-view.tsx`                      | `ShellView`: the root, `Desktop`, F6 (§3)                                                                                                                                                              |
| `docking-view.ts`                     | `overMain`, `followFree`, `focusOnPress`: the main area under the parts in `over`, its insets, the press's focus (§2.1, Docking)                                                                       |
| `view-bodies.ts`                      | `ViewBodies`: each view's body, kept while it moves (§3.1)                                                                                                                                             |
| `view-helpers.ts`                     | the shown views of a group, the `same*` comparers, `holds`, `anchorIn` (§3)                                                                                                                            |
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
| `layer-hosts.tsx`                     | a card's width (§3.6); `CardHost`, `PageHost`, `ModalHost` (§3.6), `KeptFrame` (§3.1, on `Kept`)                                                                                                       |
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
  its mark (§3.2): the button that brings the rail back shows the app's own icon; a panel (`panel-right`) only for an
  app with no Home. Why: the toggle is how a person gets back to that app's controls, so it shows that app.
- **Hidden UI does no work**: a view body no frame shows is paused (`dom §1`, activity), and so is a group that does not
  show (a folded rail group, the right column while the rail is hidden, a folded tab group's body); the rest of the
  shell under a modal is `inert`.
- **The app keeps what is the app's** (§5): the main area's toolbar, the status, the log, storage, commands.

## Files

The specification is split by area; every file's headings are the sections code and tests cite, by file and heading.

| File                                             | Holds                                                                            |
| ------------------------------------------------ | -------------------------------------------------------------------------------- |
| [model.md](model.md)                             | 2. The model, including the split stage                                          |
| [views.md](views.md)                             | 3. The views                                                                     |
| [keyboard-and-labels.md](keyboard-and-labels.md) | 4. Keyboard and accessibility, 5. What is the app's, 6. Labels, 7. Configuration |

## Where each section is

- 1. Principles: [README.md](README.md)
- 2. The model: [model.md](model.md)
- 3. The views: [views.md](views.md)
- 4. Keyboard and accessibility: [keyboard-and-labels.md](keyboard-and-labels.md)
- 5. What is the app's: [keyboard-and-labels.md](keyboard-and-labels.md)
- 6. Labels: [keyboard-and-labels.md](keyboard-and-labels.md)
- 7. Configuration: [keyboard-and-labels.md](keyboard-and-labels.md)
