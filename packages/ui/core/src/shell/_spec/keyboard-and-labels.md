# Mol\* UI shell: keyboard, labels, configuration

Part of the specification indexed in [README.md](README.md).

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
  shell's, and two shells never both take it. An app's own ladder comes with its root's keys (`rootKeys`, commands
  §6.7).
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
  `back(title)`, `loadFailed(what)`, `retry`, `pageUpdated(what)`, `reload` (a lazy view that could not load),
  `fullscreenUnavailable`, `fullscreenNoApi`, `fullscreenNotAllowed`.
- **Folds**: `foldedViews` (the left edge's toolbar), `foldGroup(title)`, `unfoldGroup(title)`, `fold` (⋯'s row),
  `badged(title, count)`, `changed(name)` (a changed view's mark, §3.2).
- **The menus** (`viewMenu`, `paneMenu`, `railMenu`): `dock`, `moveWithKeyboard`, `resizeWithKeyboard`,
  `adjustHint(how)` (a window's hint while it moves by keys), `resetPosition`, `float`, `splitBelow`, `splitRight`,
  `moveUp`, `moveDown`, `dockRight`, `moveToWindow(title)`, `hide`, `removeFromLayout`, `putBack(title)`,
  `hiddenMessage(title)`, `putBackMenu`, `hideRail`, `maximize`, `showEveryPane`, `arrangeGrid`, `closePane`; the layout
  rows (D2, D11): `resetLocation`, `layoutsMenu`, `resetLayout`; Move to (docking L5): `moveTo`, `moveBeside(title)`
  ("Beside Notes"), `moveOutOfGroup`, `moveBesideContent`.
- **Placements** (§2.1): a row each, `placeReplace`, `placeBeside(side)`, `placeOver`, `placeOff`; a side a view does
  not take, `notAtSide(title, side)`; a grid given views its shape does not take, `gridViews(shape, n)`; the command,
  `placeViewTitle`, `placedMessage(title, where)`; a band (§2.1, Bands), its row `placeBand(edge)` ("Band at the top"),
  an edge a view does not take `notAtEdge(title, edge)`, its menu's `bandOver`, `bandPush`, `bandEdge(edge)`,
  `bandNearer`, its fold's `foldBand(title)` and `unfoldBand(title)`, its resize bar's `resizeBand(title)`, its header's
  menu of its edge's bands `bandsAt(edge)` ("Bands at the top"; its close `close(title)`).
- **Why a move or a close is refused**: `cannotMove(title)`, `standsAlone(title)`, `layoutLocked`,
  `cannotRemove(title)`; `noPart(part)`, what the app is without (§2.2).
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
| `ShellOptions.parts`           | none: the core alone                            | an app loads and offers what it uses (§2.2)                                     | `standardParts()`, some of them, an app's own              |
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
