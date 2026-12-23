# Context menu: the specification

`openContextMenu`, `openMenuBeside`, `openMenuBelow`, `openMenuAbove` (`context-menu.tsx`): a menu of `MenuItem`s at a
point, beside a button (a rail's), under one inside its panel (a toolbar's: its start edge on the button's, mirrored in
RTL) or over one (a bar at its stage's bottom: below it only where there is no room above), with flyouts. A key hint is
written once (`mod+S`) and shown per platform (`keyHint`: "mod" never shown). A thing's menu by its kind: `ContextMenus`
(`routes.ts`, DOM-free), `installMenuRoutes` and `openRouteMenu` (`menu-routes.ts`), §3. Only the rules below are here;
the rest is in the code's comments and the styles spec (styles §7.1, floating layers).

**One menu level** (`menuLevels`, `menu-level.tsx`): the rows, their keys, the flyouts, menu aim, the side with room and
a row's preview, for every menu with rows: a context menu places it at a point; a toolbar's menu (`components/toolbar`)
in its floating layer under its button (`hosted`), its flyouts manual popovers in the top layer with it (`popovers`),
opened as the pointer comes to a row (`openOnHover`: the menu itself opened on hover), the arrow back from its first
level closing it beside a vertical bar (`back`). A host gives where the flyouts go, how the menu closes and where Tab
leaves the focus, and what shows above the rows (`header`: a context menu's title row); the level never places its first
level nor takes the focus unasked (`focusStart`). Its look is `context-menu.module.css`; what only a context menu draws
(the title row, its tools, a data color's swatch: `swatch`, the class it gives) is `title.module.css`, so a toolbar's
path loads none of it. Its rows carry a value at their end as it is (`hint`), a group's heading in place of its
separator (`heading`), a reason or none for a greyed row (`disabled: true`), and a check that follows a state while open
(`on` as a state). Why: two implementations drifted, and the toolbar's had no menu aim (its flyouts closed under a
diagonal move). A greyed row's reason is its tip beside the menu (`data-tip-side="right"`, to the other side where there
is no room), whole (a tip wraps, styles §10). Why: below the row it covered the next rows and was cut at one line.

**Its width** is its longest label's, up to 320 px: past that a row's quiet text (a value, `hint`) wraps first, at its
end, then its label; a key (`kbd`) never does. A row grows with its lines. Why: a value of a sentence made a menu as
wide as the window.

**A row is an action** (action §1) and where it goes (`id`, `separated`, `hint`, `items`): what it says of itself is the
action's, read as the menu opens and followed where it is a state. One that names a command nobody registered is left
out.

## 1. Checked rows

- **A choice** (`choice` on every item of it, the chosen one `on`): `menuitemradio` rows, the chosen one in the accent
  with a check at its end, focused first when the menu opens (a flyout too, from →, or from a press when it holds a
  chosen row: a press on a flyout without one leaves the focus on its row; none chosen: the first usable row), and so in
  a toolbar's menu and its submenus opened from the keyboard or a press (not by hover: the focus stays where it was); a
  second press on a toolbar button whose menu it opened closes it, the focus back on the button. Every row of the level
  keeps the check's slot, so the labels hold one column. Why: a choice reads as one list, and the person starts from
  what is chosen.
- **An on-off row** (`on` its state, true or false): `menuitemcheckbox`, a check at its end when on, not the accent (no
  choice is made). It is not focused first. Only the toggle rows take the check's slot: a menu with one toggle (a layer
  list's "Show legend") gives the other rows no empty column. Why: a toggle is one row's state, not a list's.
- **A row with a submenu says no state**, whatever its action's `on`: its arrow stands at its end, and its rows say
  which is on. Why: an unchecked row's mark is not drawn, so the arrow of one that was off was not either.
- **A key and a check** on one row: both, the key then the check, in one trailing cell (as a key and a submenu's arrow).
  Why: a checked command keeps its key in sight, and the check is the row's state.
- A run closes the menu either way; the host reads the state again the next time it opens the menu, unless `on` is a
  state, which the row follows while open.

## 2. Submenus: menu aim

- With no flyout open, resting on a submenu's row (`restMs`, 300 ms) opens it. With one open, another row of its level
  takes over at once, unless the pointer heads into the flyout (`aimsAt`: inside the area spanned by where it was and
  the flyout's four corners, their convex hull, the flyout widened 8 px above and below): the flyout stays, each move
  restarting the wait, and the row under the pointer takes over once it stops (`AimStopMs`, 100 ms) or turns away. Why:
  a diagonal move into a flyout crosses the rows between; a time window alone switched or closed it under the pointer;
  the four corners, not the near two: a flyout moved to stay in the window reaches above or below its row, and a move
  toward its far part is aimed at it too. Where it was is the move before.
- **A pointer at rest opens, switches and previews nothing** (input §1): the row that comes under it (the menu opened
  there, a scroll, a layout) waits for its first move; a wait already running goes on. Why: a menu opened by a press
  showed the submenu, or drew the preview, of a row nobody pointed at.
- **Hover is a mouse's or a pen's**: a touch's pointerover, sent before its tap, starts no preview, no rest and no aim
  (the tap does what it does); a level that opens on hover (`openOnHover`) takes a mouse's alone. Why: a long press's
  menu previewed the row under the finger, and a toolbar's menu opened on a mouse's hover only.
- **Placed once**: a flyout is placed as it opens, beside its row, and closes as what it hangs from moves: its level
  scrolls (the deeper flyouts of a scrolled flyout), the window resizes, the page or what holds the first level scrolls,
  or the host places the first level again (a toolbar's floating layer following its button). Another panel's scroll
  moves nothing it hangs from and closes nothing (a row's preview may scroll a list to what it shows). The focus in a
  closed flyout goes to the row it opened from. Why: placed by a transform, it stayed where its row had been.
- **The side with room** (`flyoutSide`): a flyout opens to the right of its menu unless it would leave the window, then
  to the left; never over its parent menu. Where neither side holds it whole, it opens on the roomier side, as wide as
  the room there, clipped, its labels cut with an ellipsis (`data-narrow`). Why: clamped into the window, it covered the
  rows it came from. Right to left is not mirrored (the rule says right, then left).
- **The arrows**: in every level, → opens a row's flyout and ← closes the flyout it is in (the focus back on its row),
  whatever side the flyout opened on, as native menus. Only a toolbar's first level beside a vertical bar goes back to
  its button by the arrow toward it (← for a menu on the right, → for one on the left: `back`, by its layer's
  `data-side`). Why: the keys a person knows from native menus; the bar's way back points at the bar.
- **A submenu built when it opens** (`MenuItem.items` a function returning the rows): called once each time the submenu
  opens (a click, →, Enter, Space, the rest), never to draw its row: the row has its arrow, `aria-haspopup` and
  `aria-expanded` from the function alone; a press on its open row builds nothing again; a press goes in to a chosen row
  of what it built. Why: rows that cost (every target of a move, read from the host) are built for the person who opens
  them, not for every menu that only shows the row.

## 3. Menus open on the press

- `installMenuPress(root)` (the shell installs it): a pointer's press on a menu button (`aria-haspopup="menu"`: every
  "…", a view's menu) runs the button's click at once, so the menu opens under the pointer still down, that button its
  anchor. The press lasts until its release: a menu that opens a moment later (its items read first: the State tree's
  "…") is the press's too. Moved past `DragSlopPx` (4) onto a row and released there, the row runs: one gesture, not two
  clicks. Released on the button, the menu stays. A press on the button of its open menu closes it. The click that ends
  the press is eaten; a key's click (detail 0) never is, and a press cancelled or lost (`pointercancel`, the window's
  blur) is forgotten at once, and so is one its install started when that install ends (its scope disposed, its
  uninstall; the press carries its install, so an anchor or root torn down first does not keep it: the press is module
  state, and a later key's click elsewhere read as the pointer's). Why: the author's pick of Linear's menus.
- **One menu by the kind of the thing** (`ContextMenus<T>`): the app gives `kindOf(target)` and a route per kind
  (`route(kind, { rows, more?, title?, steps? })`, one a kind); other parts add rows to a kind by name
  (`contribute(kind, { rows, after? })`: after the row `after`, else at the end; merged in registration order). A row is
  an action (action §1: its own, or `{ command }` read through the menus' `source`) or a choice (`items`). At most
  `MenuMostRows` (9) rows show; the rest, and the route's `more` always, go under More… (a submenu, a hairline above
  it). Where the target is in the selection the app reports (`inSelection`) and `selectionKind` has a route, the menu is
  the selection's, so a row acts on the set. `packages/ui/core` names no kind, level or word of an app; its own words
  are `ContextMenuLabels`. Why: each surface built its own menu, and the same thing got two; past nine rows a menu is
  searched, and the command menu is for that.
- **The routes** (`installMenuRoutes(el, menus, find, { hold, holdMs })`, one delegated listener a container): `find`
  maps an event's target to `{ target, anchor }`; `contextmenu` opens at the pointer; the menu key and Shift+F10 under
  the anchor (the menu takes the focus, so the `contextmenu` the browser sends after the key is the menu's own); a press
  held `holdMs` (`HoldMs`, 500) within `DragSlopPx` opens at the press, on touch or a pen always and with `hold` on a
  mouse, the click that ends it swallowed (it picks nothing). A hold is its first pointer's: another pointer's press
  cancels it (a pinch), its moves do not count. A `contextmenu` while a hold waits (Android's long press, a Mac's
  ⌃-click) cancels the hold and opens the one menu; a Mac's ⌃-press and a press on a menu button (a row's ⋯) arm none. A
  right-drag past the slop opens nothing (it panned). `RowMore`'s `menu` opens the same menu under its button.
  `openRouteMenu` opens at a point, under an element (`{ below }`) or over it (`{ above }`: the selection bar's ⋯ in a
  bottom row). One route menu is open at a time (`openRouteMenu`): a menu closing after another opened leaves the other
  (a token), and a target with no menu leaves the open one.
- **A menu ends with its UI**: the root it was opened in removed, or emptied, while it is open closes it (`onRemoved`),
  its listeners on the page (Alt+↑ ↓, the presses, the window's scroll) with it. Why: a viewer closed with its menu open
  left a key of the page's taken, and a menu over nothing.
- **The title row**: the route's `title` (the app's words). With `steps` (the target's place on a path, selection §2's
  `steps` and `at`, and the thing at another step), widen and narrow buttons at its end, each named with the level it
  goes to and its key (an empty slot at the path's end); they and Alt+↑ ↓ re-open the menu for the thing one step up or
  down, at the same point, along the same path (narrowing goes back down it). A step whose thing has no menu (no route,
  no rows) is greyed. Alt+↑ ↓ are taken in the capture phase, before the menu's arrows, only while a menu with a path is
  open and only where a step opens a menu. The buttons are menu items above the rows, reached by ↑ from the first row
  only (Home, End and ↓'s wrap keep to the rows), never the row a menu opens on. Why: depth is a choice made after the
  click.
- **Its first focus**: opened by the pointer, the menu itself takes the focus and no row is ringed (↓ goes to the first
  row); from the keyboard (the menu key, Shift+F10, a key's click on ⋯, Alt+↑ ↓), its first row. Why: a ring where the
  pointer opened it reads as a choice already made.
- **Not a button with a press of its own** (`data-own-press`): a `Toolbar`'s, whose press is held for its menu and whose
  click runs its action (a split button: Reset the camera, Orient). Why: a synthetic click on the press ran its action
  and its held state was never cleared.

## 4. A row's preview

- (`MenuItem.onActive`): called each time a row takes the focus or the pointer (a flyout's too; not for a greyed row),
  by the person's move: never for the focus a level gives its chosen or first row as it opens. Why: a press on Move to
  showed a drag preview the person never pointed at. The function it returns ends the preview: called when another row,
  a greyed one too, takes the focus or the pointer, and when the menu closes (a choice, Escape, a press outside), before
  a choice's `run`. Why: Move to's active row shows the drag's preview, and nothing is left drawn when the menu goes
  (docking L5). A row's preview starts once while the row stays active (a pointer over its parts, a focus after the
  pointer, do not restart it), and ends with the level that holds the row: a flyout closed alone (Escape, ←) ends its
  row's.

## 5. The theme of where it opens from

- A menu and its flyouts take the theme of the element they open from (`from`, else `anchor`:
  `closest('[data-msui-theme]')`, set on each level only where it differs from the theme where the menu is put: the
  attribute re-declares the theme's tokens, which would drop a host's overrides on the UI root); the routes pass the
  thing's anchor (`find`'s) and `{ below }`'s or `{ above }`'s element. Neither: the theme of where it is put (`root`).
  Why: a menu is put in the UI root, and one opened from a dark part of a light page (a stage's chrome in the canvas's
  ink, a dark pane) drew light; the dock's preview takes the canvas's theme the same way.
