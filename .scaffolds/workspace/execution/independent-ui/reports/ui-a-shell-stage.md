# The shell and the stage: what to keep, merge, move and remove

Read on `upstream/library` (51e60324c). Paths are under `packages/ui/core/src/` unless they start with `packages/`.
Two tests give each verdict: can an app of another domain take this part alone, and does it know an app's words.

**In short**

- The stage passes the first test: it imports nothing of the shell. The shell does not: `ShellView` brings 62 shell
  modules (14,500 lines) in one piece, whatever the app uses.
- The rows and headers every view is made of (`ViewRow`, `ViewEmpty`, `ViewStack`) sit inside the shell, though they need none of it.
- The biggest gap: an app cannot change the layout *for a while* (fold a panel during a mode, then give it back) without that change being
  saved, and it cannot ask who made a change. A dense app wrote about 400 lines around it.
- Seq\* imports nothing from the shell, the stage or `forms/`.
- About 2,500 source lines here have no app using them: the toolbar line, the stage's tools, the stage card, the settings form, linked panes.

"Lines brought along" below are runtime imports, followed by script (type-only imports left out, the DOM runtime's 5,100 lines not counted).

## The modules

Users: **S** Struct\* and its extensions, **D** a dense app (several canvases, strips, a map), **L** only the library itself,
**T** only stories and tests. Seq\* uses none. "Lines" are the source file's, CSS after the plus.

### Shell: the layout as a value (no DOM)

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `layout.ts`, `layout-types.ts` | 110, 202 | the layout's types, one entry | S D L | keep | takeable alone (12 modules, 2,000 lines) |
| `layout-ops`, `layout-move`, `layout-normalize`, `layout-edges`, `layout-index`, `layout-tree`, `layout-geometry` | 468, 95, 275, 182, 254, 26, 122 | pure operations on it | S D L, through `layout.ts` | keep | same |
| `layout-persist`, `layout-store` | 133, 227 | read, check, save, reset, named layouts | L | keep | named layouts have no app user; the reset uses the same path |
| `keep.ts` | 113 | writes the layout to a store after a pause | S D | keep; gains decision 3 | imports only a listener |
| `folds`, `fold-place` | 145, 94 | who folded what, where a fold goes | D L | keep; gains decision 3 | |
| `crowded`, `give-way` | 215, 53 | folds a column when narrow; a conditional view gives way | L | merge into decision 3's holds | `crowded` is already a hold of its own |
| `move-rules`, `person-acts` | 129, 143 | locks, the person's undo steps | L | keep | |
| `free-rect` | 359 | what the panels leave free | L | keep; gains decision 4 | |
| `bands` | 503 | strips along the content's edges | S D, through the model | keep, as an optional part | |
| `placements`, `placement-items` | 712, 246 | a view over, beside, or in place of the content; its menu rows | D | keep `placements`, optional; from `placement-items` keep `placementRows` | `placementItem`, `overItem`, `paneToggle`: T |
| `region-sizing`, `region-sizes`, `pane-state` | 166, 226, 296 | panes' sizes, titles, status | L | keep | |
| `pane-map` | 114 | links between panes, a map by pane | T | remove | in none of the apps, extensions, examples |
| `view-registry`, `view-placement`, `view-state`, `changed-views` | 196, 180, 43, 97 | registered views, homes, subjects, "changed" marks | L (S marks changes) | keep | |
| `shell-model`, `shell-region`, `shell-moves` | 736, 161, 282 | the model and two halves of it | S D | keep the model; `shell-region` folds into it once parts leave | a base class made only to split a long file |
| `shell-chrome`, `shell-presentation` | 148, 109 | cards, pages, modals, expand, mode | L | merge into one optional layers part | |
| `shell-types`, `shell-labels` | 547, 378 | types, words | S D | keep, split per part | one file knows every feature |
| `shell-commands`, `view-menu`, `move-to` | 319, 323, 282 | commands, a view's menu, Move to | S D / L / L | keep | `view-menu` forces 41 modules |
| `contributions` | 67 | orders and patches a contributed list | S | move beside `contribution-list.ts` | nothing of the shell in it |
| `view-helpers` | 118 | small readers of the model | L | keep | |
| `card-width`, `pane-across` | 39, 26 | one measure each | L | merge into their one user (`shell-view`, `dock-tree`) | |

### Shell: the view

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `shell-view` | 414 + 1,457 | the frame | S D | keep, composed (decision 2) | imports every part itself |
| `dock-tree` | 795 | draws the tree | L | keep | |
| `region-view` | 365 | panes, over and in-place views | L | split: panes stay, placements go to their part | |
| `band-view` | 728 | draws bands, their header, menus | S (`FoldedBands`), L | keep, optional part | also makes the shell need the stage |
| `windows-view`, `layer-hosts`, `compact-view` | 316, 262, 196 | windows; cards, pages, modals; the small-screen sheet | L | keep, an optional part each | |
| `rail-view`, `rail`, `folds-view` | 407, 141, 177 | the rail, the fold edges | L | keep; the Mol\* star default moves out | `rail-view.tsx:390` |
| `view-bodies`, `docking-view`, `shell-overlays` | 186, 103, 188 | kept view bodies; docking over; busy and file drop | L (S types its busy state) | keep; busy and drop leave for `components/` | they need no shell |
| `dock-drag`, `dock-session`, `dock-overlay`, `dock-targets`, `dock-read`, `dock-source`, `dock-clear`, `dock-folds`, `dock-load` | 420, 417, 532 (+162), 651, 193, 105, 144, 159, 52 | dragging views; most of it loads at the first press | L | keep, an optional part | |
| `view-frame` | 605 + 615 | the frame of a view, and the rows and headings inside it | S D | split (decision 1) | the parts used most need no shell |
| `view-split` | 158 + 65 | two parts and a divider | S | move to `components/` | brings nothing else |
| `section-list` | 102 | a view's contributed sections | S | keep | reads the model |
| `pane-label` | 95 | a canvas's name and menu | D | keep; takes its menu as a prop | brings 42 shell modules for one menu |
| `badge` | 85 | a count on a tab | L | keep | |
| `view-handle`, `handle-menu` | 46, 35 | drag a view by any element | D, L | merge into one | |
| `pane-across-bar` | 66 | a drag bar for a short pane | L (D uses the option) | keep in `dock-tree`'s part | |
| `fit` | 35 | the size at which nothing is cut | L | move to `components/`, take a least size | the dense app wrote its own |

### Stage, forms, the rest

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `stage`, `stage-model` | 640 + 504, 425 | the canvas and the slots over it | S D | keep | no shell needed; hover label and empty mark come along |
| `stage-idle`, `press-guard`, `stage-labels` | 137, 101, 28 | hides idle chrome; a drag's guard; words | L | keep | |
| `hover-label` | 388 + 111 | what is under the pointer | S D, through the stage | keep | works alone |
| `canvas-ink` | 149 | readable colours on any background | S (type), L | keep | works alone |
| `corner-stack` | 117 + 31 | a corner's parts, "N more" | L (bands) | keep; S takes it | S has the same thing twice |
| `empty-stage` | 57 + 43 | the empty canvas's mark | D (type), L | keep | |
| `glass-empty-mark` | 17 | the Mol\* logo as that mark | S | move to Struct\* | a brand |
| `toolbar` | 234 + 48 | a pill of buttons in a corner | S | keep | |
| `toolbar-line-model` | 332 | what fits on a line, in which order it yields | T | keep | pure, imports nothing |
| `toolbar-line`, `-parts`, `-types`, `-subject` | 583 + 161, 151, 145, 192 | a line with five fixed segments | T | merge into one line of items (decision 6) | the segments are one app's layout |
| `stage-tools` | 424 | a tool takes a press before the camera | T | keep; both apps take it | two apps wrote their own |
| `stage-card` | 120 + 78 | a card at the top left | T | merge into the one card (decision 5) | |
| `stage-block` | 44 + 53 | the surface of a small bar | D, L | keep | |
| `placeholders` | 402 + 86 | stand-in canvases | T, unpublished | move to `_stories/` | not library code |
| `forms/params-form`, `flat-fields`, `labels`, `params-paths` | 508, 178, 114, 103 | a form's model, labels, paths | S D | keep | DOM-free |
| `forms/settings-view` | 159 + 31 | a settings page | T | remove | Struct\* has its own; nobody took this |
| `contribution-list.ts` | 49 | a list that modules add to | D, L | keep, with `contributions` | |
| `state.ts` | 38 | small state helpers | L (39 files) | keep | |

## 1. What the apps built beside the library

| Where | What it does | What the library needs |
|---|---|---|
| `packages/struct/viewer/src/layout.ts:69-` (`PanePlaces`, 213 lines) | remembers whether a pane floats and where; follows resets | a view's last place kept in the layout (decision 7) |
| `packages/struct/viewer/src/bands.ts:33-90` | stores a strip's size, because the strip leaves the layout when hidden; keeps telling its height against the library's own observer | the same, and a content height the view gives that wins |
| `packages/struct/viewer/src/panes.ts:59-124` | a list of open panes, with a "busy" flag to tell its own changes from the person's | who made a change (decision 3) |
| `packages/struct/viewer/src/overlays.tsx:25-88`, `stage.tsx:190-200` | a corner's parts with "N more" / "Fewer" | nothing: use `CornerStack`, which does this |
| `packages/struct/viewer/src/viewer.tsx:573-733` | keys and presses when the focus is nowhere; finds the canvas by attribute (`:637`, `:682`) | the stage hands out its canvas element (decision 8) |
| `packages/struct/viewer/src/theme.ts:150-166` | removes a strip's padding, lines and surface through `data-group`, `data-view-body` | a `bare` option on a view |
| `packages/struct/viewer/src/views/selection/clip-draw-layer.tsx:195-208` | a transparent layer that catches a drag | nothing: use `stageTools` |
| `packages/seq/viewer/src/mount-hidden-tracks.ts:75-100` | paints a count over a toolbar button by hand | a toolbar button's count (today its badge is an icon only) |
| `packages/seq/viewer/src/behaviors/keys-panel-dom.ts:20-60` | its own floating panel: surface, scroll, Escape | the one card (decision 5) |
| a dense app | temporary folds and their undo; strips around a grid; corner cards; its own toolbar line and tools; its own column fit | decisions 3, 4, 5, 6 and 8 |

## 2. The same thing twice

- **Corner parts with "N more"**: `stage/corner-stack.tsx` and Struct\*'s `overlays.tsx`.
- **A floating card**: `StageCard`, an over view with `overFrame: 'card'`, one with `overSize`, a window, Seq\*'s keys panel, a dense app's cards.
- **A toolbar that yields**: `ToolbarLine`, and a dense app's own fit in the same order.
- **A tool that takes the press**: `stageTools`, Struct\*'s draw layer, a dense app's binder.
- **Contributed lists**: `contribution-list.ts` (come and go) and `shell/contributions.ts` (order and patch).
- **A temporary fold**: the crowded rule's (`by: 'shell'`, taken out before saving, `crowded.ts` `persisted`), and an app's own.
- **8 px from the edge**: the token `--msui-stage-edge`, and the number again at `shell/band-view.tsx:157`.

## 3. The waiting needs, checked

| Need | Today | Where |
|---|---|---|
| A tab's count beside its name, not on it | true | `shell.module.css:1156-1163`: placed over the tab, room only in its least width |
| Strips around a grid of canvases | true | `free-rect.ts:277-300`: strips lie along the content's own box, which in a grid is one cell |
| Panes' rectangles, and an app's layer over all of them | true | the model gives the content's rectangle only; `ShellView`'s `over` is two bottom corners (`shell-view.tsx:75`) |
| A cut row that looks cut | true | `view.module.css:368-376`: a fade, no ellipsis |
| A row that keeps its count, a tree that keeps its name | half true | in a row the name keeps its width before the description (`:379-386`), but what trails never shrinks, so a long tail cuts the name |
| A header that keeps its title before its kind | true | `view.module.css:72-74` (title shrinks to 0), `:99-100` (kind never shrinks); it goes only when the header is under 240 px (`:540`) |
| A title never cut mid-word | true | the same fade; no fall back to the icon |
| First tap on a compact tab shows the sheet | true, a bug | `compact-view.tsx:147` closes on `picked`, while `:79` already hides a folded group's view: the first tap only unpicks |
| Compact tabs can be found by view | true | `compact-view.tsx:138-150`: no key on the tab |
| A hidden strip, placed again, shows | true, a bug | `layout-move.ts:54-56` compares with the view already unhidden, answers "unchanged" and writes nothing; `placements.ts:451` then says it worked |
| A strip scrolls with the library's bar | true | `shell.module.css:465-470`: a plain scrolling box around a `ScrollArea` that never scrolls |
| Controls at least 24 px | true | small buttons are 20 px (`styles/foundations.css:223`); `--msui-touch-target` is read in four stylesheets and set nowhere in the library or Struct\* |
| Escape closes a view over the canvas | there | `shell-view.tsx:221-231` |
| The status keeps clear of the corner's toolbar | there | the stage measures it |
| A toolbar's items yield one by one | there, unused | `toolbar-line-model.ts` |
| A drag's every sample for a tool | there; only the pen's pressure is missing | `stage-tools.ts:37-52` |

One mechanism each answers several: **one rule for cut text** (name first, extras dropped whole, an ellipsis) takes the
five rows about rows, headers and titles; **the main area as a frame** takes strips, rectangles and the app layer.

## 4. Where the documents and the code disagree

- `stage/_spec/README.md:474` and `.scaffolds/ui/design/shell.md:181, 469` list `ToolbarLine.idleHideMs`; the code has none (idle is the stage's).
- The stage spec's file table leaves out `stage-idle.ts` and `press-guard.ts`.
- `.scaffolds/ui/design/docking.md:264` names `edges.ts`; the file is `layout-edges.ts`.
- `.scaffolds/ui/status.md` says slice 9 is at its first gate, with its stage work still to design, and slice 11 at Gate 1. Both are built: the props
  are in the code, and slice 11's checklist ticks all three items. Slice 9's own `state.md` says both "not started" and "merged".
- `placements.ts` promises that a refused placing changes nothing and an accepted one places; the hidden strip above breaks the second.

## 5. What a person sees

| The same job | Struct\* | Seq\* | A dense app |
|---|---|---|---|
| A floating card | a window with a frame | its own panel, no title bar like the shell's | its own card: header, fold, close |
| Scroll bar in it | the library's | the browser's | the library's |
| A strip's scroll bar | the browser's | – | brings its own area |
| Tools on the canvas | a pill at the bottom right, "View options" | a small toolbar | a line across the top |
| A count on a button | the library's pill | painted by hand, other sizes | the library's |
| Nothing to show | `ViewEmpty` with an action | a disabled button with its reason | `ViewEmpty` |
| A long name | fades | – | fades, or its own word fit |
| A drag tool | its own layer | – | its own binder; neither's tool code handles Space for the camera, as the library's does |

## 6. The proposal

In order of dependency; one pull request can hold them. Line counts are estimates from the files named, tests not counted.

| # | Decision | What each app gains | Deleted | Size, risk | Needs |
|---|---|---|---|---|---|
| 1 | **A view's parts leave the shell.** `ViewRow`, `ViewEmpty`, `ViewStack`, `ViewToolbar`, `PinnedHeader`, `SwitchRow`, `RowMore`, `ViewError`, `view-split`, `fit`, busy and file drop go to `components/`. One cut-text rule there. | Extensions stop importing the shell for a row. Seq\* can use them. Names stay readable everywhere. | few; about 60 import lines change | medium, low | the cut-text rule of the components area |
| 2 | **The shell in parts.** The core is the layout, the docked tree and the frame. Bands, windows, layers (card, page, modal), placements, the rail, compact and dragging are each a part given to the model and the view. Words and types go with their part. | An app of another domain takes docked panels alone. The dense app drops cards and pages it never opens. | about 250 (`shell-region`, `shell-presentation`) | large, medium: every write passes the model | 1 |
| 3 | **Holds, and who did it.** `shell.hold(name, change)` changes the layout for a while: undone by its handle, never saved, never over what the person moved since. Every layout change says who made it. The crowded rule becomes a hold. | Struct\*: no busy flag. Dense app: modes, focus and yielding by one rule. | about 400 in the dense app, 40 in Struct\* | medium, medium | before 2's bands part |
| 4 | **The main area is a frame.** Strips lie around all panes while there is a grid. The model gives each pane's rectangle. An app gets a layer over the main area. | Dense app: strips and cards over a grid. Struct\*: nothing changes with one canvas. | about 215 | medium, low | 2 |
| 5 | **One floating card.** Title, fold, close, scrolling body; placed in a corner or over the content. It replaces `StageCard`, `overFrame`, `overSize`. Windows keep dragging and use its frame. | Seq\*'s keys panel and the dense app's cards look alike and close alike. | 200 in the library, about 700 in apps | large, medium | 1, 4 |
| 6 | **One line of items.** The pure fit stays. `ToolbarLine` becomes a line of items, each with its forms and its priority, without the five fixed segments. Both apps take `stageTools` (pressure added), Struct\* takes `CornerStack`. | One yield order, one tool behaviour, Space for the camera everywhere. | about 600 in the library, 900 in the dense app, 150 in Struct\* | large, medium | the toolbar of the components area |
| 7 | **A view's place is remembered.** Floating or docked, its rectangle, a hidden strip's size: in the layout, forgotten by a reset. | Struct\* reopens panes with no store of its own. | about 200 in Struct\* | medium, low | 2 |
| 8 | **Clean up.** Remove `pane-map`, `settings-view`, `placementItem`, `overItem`, `paneToggle`, `windowCorners`, `cardWidth` (named only in a Struct\* design story), `dropOutside`. Fix the two bugs and the tab's count. Set a 24 px least target. The canvas's element from the stage, a key on every tab. | No app reaches into the library's DOM. | about 600 | small, low | none; can go first |

**Words that move out** (with 8): the Mol\* star as the rail's default icon (`rail-view.tsx:390`), the glass logo (`glass-empty-mark.tsx`), "3D view" as
the canvas's default kind (`stage.tsx:394`; the app says it). `stage.tsx:27` takes `onThemeChange` from the logo's folder: it belongs in `styles/`.
Comments that say "sequences", "snapshots", "measurements" get neutral ones.

**What cannot be taken apart today**

| Part | What it forces along |
|---|---|
| `ShellView` | 62 shell modules (14,500 lines), and three of the stage |
| `ShellModel`, without any view | 35 modules (7,500 lines): bands, placements, windows, all of them |
| `ShellView`'s stylesheet | one file of 1,457 lines for every part |
| `PaneLabel` | 42 shell modules (9,400 lines), for its menu |
| `ViewRow` | context menus (it shares a file with `RowMore`), but no shell |
| `Stage` | the hover label, the empty mark, the segmented strip; nothing of the shell |

**A person would notice**: in a dense app, the cards' look (5), the line at the top (6) and strips around a grid (4). In Struct\*, small things: larger
targets, an ellipsis, a count beside a tab's name. Nothing moves there.

## Not read

- By name, size and imports only: `dock-session`, `dock-overlay`, `dock-targets`, `dock-tree`, `windows-view`, `rail-view`, `folds-view`, `move-to`, `view-menu`,
  `hover-label`, `placeholders`, `toolbar-line.tsx` and its parts, `forms/params-form`. Their verdicts rest on who uses them.
- `keyboard-and-labels.md`, and the ends of `design/shell.md` and `_spec/views.md`.
- Seq\*'s sources beyond its imports and mounted parts.
- "Used by nobody" is a search of sources for imports and names (apps, extensions, examples, stories, tests); names built at run time would not show.
- Nothing was run: section 5 is read from the code, not seen on screen.
