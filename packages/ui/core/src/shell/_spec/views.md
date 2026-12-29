# Mol\* UI shell: the views

Part of the specification indexed in [README.md](README.md).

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
- **In a band the body lets the wheel through** (`viewBody`, `ViewBodies`: `ScrollArea`'s `chain`, set where the view is
  shown and again as its kept body moves). Why: the band's own `ScrollArea` is around it, and an inner area with nothing
  to scroll kept the wheel from both.
- **The panel header is one pattern** (the author's look, 2026-11-26): beside the rail (`data-head="rail"`) a view's
  header is the rail's padding (`--msui-shell-head-inset`) over a row as tall as a rail item (`--msui-shell-head-row`,
  the step's button), their sum `--msui-shell-head`; its title, actions and ✕ are centred in that row, so on the rail's
  first item. The tokens are the shell's (`.shell`, and `.dock` where the steps set the button); no view sets its own.
  Why: a header 36 high with its content centred sat half the padding above the rail item's centre.
- **A header stays while its body scrolls**: the frame's header and body are this rule; a panel inside a view (a list's
  inspector, a section's details) takes it as `PinnedHeader` (its header a row outside the scrolling element, the body a
  `ScrollArea` under it, a block's gap apart, so its action bar touches no field), never a sticky row of its own. Why: a
  header that scrolls away with its body loses what the body is of.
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
  draft or a plot's zoom survives popping out, docking back and folding. A body taken out of the document loses its
  scrolls (the browser's), so `ViewBodies` keeps where its parts were scrolled to and puts it back as soon as the body
  is in the document (a part hidden in it, as it gets a box); what the view then scrolls to (`show`'s `section`) stands.
- **What drags** (§3.10): a tab (its view), a docked view's header (its view), a group header's empty part (its group,
  `moveGroup`: a header with tabs), a rail button or a folded edge's button (its view), a band's end (its view: the band
  has no header and no title, D10, so its fold and ⋯ are its handle; a click on them stays theirs, a press moved past
  the slop drags the view to the same targets as any view's, another edge's band among them), a window's header (its
  window: §3.4); only for views the person may move (`mayMove`: chosen, not locked), else a press stays a click. Under
  `locked` a chosen view's press, moved past the slop (or held, on touch), starts nothing and says `layoutLocked` once
  in the polite status; a fixed view (not chosen) says nothing: it is the app's frame. Not a header's buttons or fields.
  A tab, a rail view button, an edge button and a compact bar's button carry their view's ref (`data-ref`): the drag
  reads it, and a test or a tour finds it. Why: titles repeat (two instances, two views of one name), and a badge
  changes the name.
- Every frame has a ✕ (`close`, as the person's act): a docked view's hides its open view where it is, in every group,
  the rail's too (its column stays; the rail's buttons fold it; an on-demand view's goes back to the view it was shown
  over, §2), a pane's hides its views, a window's hides its views in it, a card's, page's and modal's close it. A view
  with `removable: false` has no ✕ (nor Remove from layout, nor a row in Put back ›: the person never hides it); its
  group's fold button stays, and a window whose open view is such has no ✕ (a window's ✕ docks nothing and hides
  nothing: absent, the simpler). The layout menu (Float, Dock, Split below, …) is a right-click or Shift+F10 on the
  header (and on a tab or a rail button); a ⋯ button for it only with `ShellView`'s `viewMenu`. Why: closing is what a
  header's button is for; moving a view is rarer. The person's ✕ or Remove from layout (`close` by the person) says
  "<title> hidden. Put back from ⋯", or "from the eye button" when no frame shows (`hiddenMessage`), in the polite
  status (`ShellModel.said`, said by the announcer, dom §7); the app's close is silent. Why: nothing else says a hidden
  view is not lost.
- **The header's order** (a docked view's): the title (or tabs), its `kind`, the view's own actions, ⋯ (the layout menu:
  Fold, Move to ›, Float, Dock right, Remove from layout, Reset location, Layouts ›, Reset layout, Put back ›), then at
  the outer end ✕ and the **fold button** (the group's: it folds the column to its edge or into the rail, a lower group
  or the bottom group down; a folded lower group's unfolds it, "Unfold <title>"), in that order, for every app (no
  option). A view's own buttons are the header's size, 24 px to press with a 12 px icon, whatever size they ask for: one
  row of buttons, one size. A group of one view shows both; a `removable: false` view has no ✕. Why: ✕ is the open
  view's (it hides it, never folds), the fold the group's: two acts, two buttons; the button that puts a part away is at
  the end.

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
  a menu. Measured by one `ResizeObserver` on the rail, recomputed when the rounded height or the entries change. An
  item whose command nobody registered (action §2) is no entry: it takes no room, a group of them alone draws no
  section, and it is not under More.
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
  pointer. A view's badge is on its button (§2, Badges), read in its name.
- **A changed view's mark** (`ShellModel.markChanged(ref)`, `changedViews`, `changed-views.ts`): an app says something
  changed in a view out of sight (a result arrived, a list grew); a 6 px accent dot (`data-changed`, drawn by the
  shell's style: inside the shell only; `CanvasText` in forced colors; on a small icon button 5 px, at the button's
  corner, clear of the glyph) at the top right of wherever the view's button or header stands: its rail button and its
  tab, the left edge's folded button, the compact bar's button, the fold button of its group folded to its header (a
  single view has no tab), and a button that stands for several views when any of them is marked (the folded bottom's,
  the rail's and the compact bar's More, whose menu rows read it too); until the view shows; a view showing is never
  marked. Read in the button's name (`labels.changed`: "Notes, changed"); a badge is drawn in its place. Whether a view
  shows is its body's activity (`ViewBodies`: in a frame that is shown and not paused), so a shell with no views drawn
  marks and never clears. A mark goes with its view: unregistered, or out of the layout and every layer (an instance
  closed), it is forgotten, so the view shown again is not marked from before; a ref that is not there is not marked (an
  unknown one warned). Why: a badge counts what the app counts; the mark only says "look here", and goes once looked at.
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
  view showing; a canvas alone in a pane has no header, so it does not count); where the rail is not drawn (no such
  part, no rail column, or `layout.rail` false), the shell's corner has it on the same condition (`PutBack`, the core's,
  before the rail's toggle; not in compact). Why: a group of only hidden views draws nothing, a column of them folds to
  its edge, and with only the content left no frame shows a ⋯: a view hidden there would be lost. A tab's (Shift+F10
  too) is the menu of where it is: the view's docked or in a window, the pane's (`paneMenu`) in the main area and its
  top overlay.
- **The rail's toggle** (`railToggle` prop, default on): a Hide button (`railHideIcon`: Lucide's `panel-right-close`, a
  panel closing toward the rail's side, the shell's end edge; `panel-left-close` where the shell's direction is
  right-to-left (`isRtl`, read once the rail is in the document), the rail then on the left; the rail menu's Hide the
  rail the same icon; never the eye-off, a thing's visibility everywhere else, nor the fold's chevrons: "Hide the rail
  and the views beside it") ends the rail's foot; with `layout.rail` false the rail and every group of the right column
  are gone, and a star button in the shell's corner (`RailToggle`, model §2.1, The corner; "Show controls", not in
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
  one the tabs shrink, each label cut (styles §10) down to its icon and a few letters, so the header's ✕ and menu stay
  whole and no tab is cut against them; a shortened label is `data-tip-overflow` (its whole text in the tooltip), and a
  badge stands beside the name, whole, with its room in the tab's least width. Why: a strip that scrolled under the ✕
  cut a title mid-letter; a count over the name's end was read as a part of it.
- **What a folded group draws: as little as it can, never twice** (the main area is the centrepiece): an edge container
  folded whole draws none of its groups in the tree. **The right column** folds into the rail (§3.2). **The left
  column**, and the right one in a shell without a rail (§2.2), folds to its edge (`FoldedEdge`): a strip
  `--msui-shell-edge` (28) wide at the shell's edge, a vertical `toolbar` of its views' 24 px icon buttons (its lower
  groups' views too, a hairline between groups), each with its badge and its title as the tip; a press on a button
  unfolds the column on that view, on the strip's own part unfolds it. **The bottom group** folds to one button
  (`BottomFoldButton`): its icon (`panel-bottom`, or its one view's), the sum of its views' badges, their titles in its
  tip and name ("Output · Notes, 4"); a press unfolds it on the view it showed last; where: `bottomFold` `rail` (the
  rail's foot; the handle when no rail shows) or `handle` (`BottomHandle`: a tab at the main area's bottom edge, 8 px in
  from the group's start, raised as the stage's pills); the main area at full height. **A head its part rested alone**
  (§2, Folds: the column open under it): the left column's shows its 32 px header at the column's top, as a lower group
  folded on its own; the right column's draws nothing in the column (the rail is its strip: its views keep their buttons
  there, none selected; a press on one unfolds it); the lower groups take the column's height, the column's width
  unchanged. **A lower group** folded on its own shows its 32 px header inside its column (its tabs, ✕ and its unfold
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
  moment's narrow width (a page still laying out) left a panel at its least size for good. The region's panes, which
  give way to the main area's size, get theirs back the same way as it grows (one sized since is as sized). **A band's
  resize bar** (`[data-band-resize]`, on its inner edge) is a splitter of its own (§2.1, Bands): the same drag and
  arrows, from `MinBandSize` up to its cap (`bands.capOf`), the kept size its band's; a double-click fits it again
  (`bands.fit`).
- **The crowded rule** (`crowded.ts`, in the one write path: `RegionSizing`): when even the least sizes of the columns
  that take their size (`MinGroupSize` each, a folded left column its edge, the rail) leave the main area under
  `MinMainSize`, the side column opened last folds (its edge or the rail shows its views' buttons); one that opened in
  the same write is kept while another can fold (the person unfolding a column while crowded folds the one opened before
  it), and a column that does not fold (a group beside the main area) is passed for the next; one the app rested takes
  no room. Never while one column alone takes its size (narrower is compact's, §3.7), and only in the desktop mode
  (`mode` `desktop`: not compact, below `compactWidth`, nor embedded). **Whose fold**: caused by the person's own act (a
  third column opened at a crowded width), the person's (`by: 'person'`), part of that act's one undo step, unfolded by
  hand only; caused by anything else (a narrower shell, `setWidth`; an app's write), the shell's (`by: 'shell'`: a fold
  of the column's head that folds it whole, never unfolded by an app's `wake`) that adds no undo step, is never saved
  (it is a hold a side, named `crowded`: §2, Holds) and unfolds by itself once the width gives it room again. Why fold
  rather than squeeze: under its least a column cuts what it shows, and under `MinMainSize` the content is no longer the
  centrepiece. Why the shell's own fold: a moment's narrow width (a page still laying out) must not fold a panel for
  good.
- **A splitter's double-click fits its node to its content** (`ShellModel.fit`): a view of it that fits itself
  (`setFitter`: an app's band, back to what its content wants) does it; else the node takes the size the view measures
  (`fitSize`, `components/view/fit.ts`: the node put at its least for one read, plus the most anything in it is cut by
  along the axis: a side panel wide enough for its labels, never narrower than `DefaultColumnSize`: a form there reflows
  rather than cuts), clamped as a resize.

### 3.4 Windows

- A window (`WindowView`) floats over the main area, never over a docked group: a card (card §1) that is dragged, with a
  32 px header (its title, or tabs when it holds several views), `role="dialog"`, `aria-modal="false"`.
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
  `.msui-root` around it, where its menus open (popover §1): a tip in a menu shows. A layer inside another answers the
  pointer and the focus in it, the outer one leaves them: one tip, the nearest layer's. Why: a menu opened outside the
  shell had no layer, and an app's own layer around the shell would show a second tip.
- **A tip is whole**: a title wraps at the tip's width (240 px), never cut by an ellipsis; a short one stays one line; a
  long word breaks; never past the window's height. Why: a title that explains (why a state is so, a greyed button's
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
- **What comes under a pointer at rest has no tip** until the pointer moves (input §1), and the tip shown before it
  ends; a text field's focus shows its tip only when Tab brought it. Why: a menu or a panel that opens put a tip over
  itself, and a field the program focused (a rename, a search) is about to be typed in.

### 3.6 Layers

- **Card** (`home: 'card'`): for a short task an app wants over its panels (a panel opened from another docks instead:
  `onDemand`, §2); one at a time, in the right column's place (its width, the rail beside it; with no column, 340 px at
  the right edge), full height, over the docked groups. Closes on its ✕, Escape, a press outside (not a `persistent`
  one), opening a page, or showing a docked view. Its own width (`cardWidth`, px; `layers-view.tsx`): at least the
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
- **Busy** (`busy` prop; `BusyOverlay`, `components/busy`): a scrim and one card holding the app (`role="alertdialog"`):
  the current value's label, a progress bar (indeterminate without `progress`), Cancel while the current value has
  `cancel` (pressed, that one's). Why: the card says one task; its Cancel must stop what it says, not the first task's.
  The rest of the shell is inert; the focus goes to it (Cancel, else the card), stays in it, and goes back when it ends.
  The scrim covers the shell, the card is centred on the main area (measured, again as it resizes). Why: the task draws
  there (a video's frames), and the panel that started it (Export's form) stays in sight beside it. The overlay is a
  compositing layer of its own (`will-change: transform`). Why: a GPU canvas under it (the stage's, drawing each frame
  of a video) is composited as its own layer, and the scrim and the card painted with the page went under it, the scene
  over the card.
- **File drop** (`onDropFiles`; `FileDrop`, `components/file-drop`): files dragged over the shell show one overlay
  (`labels.dropFiles`, and `dropFormats` under it: what can be dropped); the cursor says copy; dropped, they go to
  `onDropFiles`, unless a view under the drop took it (prevented its default). Without it, no overlay and no handling.
- **No status slot**: the main area's chrome (status, chips, its toolbar) is the stage's (`stage/`), placed in the main
  area by the app.

### 3.7 Compact and embedded

- **Compact**: the tree is not rendered; the main area sits over a bottom sheet (`min(45cqh, 420px)`) and a bar of 44 px
  buttons (a touch target; icon and label, each as wide as its label asks and an equal share of the rest; out of room
  the labels are cut, styles §10: equal buttons ran the long ones together at 390 px). The sheet shows the card, else
  the view picked last (from the bar or More, by a `show`, a window opened or raised: a window is a card here); a bar
  button picked again closes the sheet; its ✕ closes the card or the window, or the sheet. Every `show` of a docked or
  window view picks it, also one that changes no layout (a view already active in an open group: `ShellModel.lastShow`,
  a new value per call); a pane's picks nothing. A view whose group is folded (the app's `rest`, a fold, its column's
  head folded) leaves the sheet, and is back when the group wakes. Why: the sheet followed the layout's open views only,
  so a show of an open one picked nothing, and the app could not put the sheet away. The bar holds the `compactBar`
  views docked beside the main area, as many as the width gives 44 px each, in their order (shared by their labels: a
  floor a button cut the longer ones); the rest are under More, then the rail's items (no rail draws them here), one
  with a menu of its own a submenu. The main area's region and bands stay as they are: their views are never in the
  sheet (a body is in one frame; taken into the sheet, its pane would be blank). No windows layer. The rail hidden
  (`toggleRail(false)`, an app's "hide the controls") hides the sheet and its bar too (the sheet's view paused, out of
  sight; the focus in it goes to the toggle that brings them back, dom §7), and the rail's toggle in the main area's
  corner brings them back: hidden controls are hidden at any width.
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
  unfolds so its groups take drops, the boxes and targets read again once: a hold (§2, Holds) that lasts while the
  pointer is over the part (its group, or its edge container when its column unfolded; and where it was rested on). The
  drag leaving it, or ending without a drop into it, leaves all as it was, whoever folded it (another hold too), with no
  undo step. A drop into it opens it for good, the person's, one undo step with the move. Why: a hover must not turn the
  part's fold, or a hold's, into the person's.
