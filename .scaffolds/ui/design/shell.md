# Shell: one layout of a main area, the parts docked over or beside it, and the views placed on it

## Intent

An app gives the shell its main area (a canvas, a document, a chart) and its views; the shell lays them out as one
thing: the main area full-size, or beside its parts, by the app's choice; the parts around it docked at the left, the
right and the bottom, each folding in place to its edge or its header; one toolbar line over the main area; views
placed on the stage beside, over or instead of the content; named chrome slots over it that yield by cutting; and the
rectangle the parts leave free as a state the app reads. Every app composes the same layout with its own views, words
and defaults, and nothing in it names an app's domain.

What the layout can express and how a view moves (a drag onto a target, Move to, one operation) is
[docking](docking.md); this design builds on it: its homes are docking's edge containers, its folds their state, its
placements named region targets. The parts are the shell's (`shell/`) and the stage's (`stage/`): the layout, the folds, the homes, the placements and
the free rectangle are the shell's model, headless; the toolbar line and the chrome slots are the stage's views over
it. An app keeps its content, its tools, its views, its words and where it stores the layout.

## Precedents

- Figma, Blender: taken, the canvas full-size under the panels, the panels opaque over its margins, the view centred
  on what is left; not taken, panels that float freely over the canvas (a docked part has one place).
- VS Code: taken, folding a side bar to its edge (the activity bar) and the panel to its header, a part folded by the
  person kept folded, a view registered late joining its container without opening it, "Reset view locations"; not
  taken, a part dragged anywhere (the layout menu moves views; shell › 2.1's "not yet").
- Google Maps, Earth: taken, one toolbar over the map that steps down to a menu as the window narrows, and a layer over
  the map (Street View's pane) placed over, beside or instead; not taken, chrome that hides the map's controls.
- JupyterLab, Linear: taken, contributions ordered by id with a rest marker and overridden by a configuration; a
  failed lazy part showing its own failure line, the rest of the app working.
- `@molstar/ui` itself: taken, its one docking model, the main area's region (split, top, maximize, grid), its ports
  (a pane's port, `PaneMap`), its layers and its compact sheet; this design extends them, it never adds a second
  engine.

## Decision

### D1. The main area: beside or under the parts

- **One option, two layouts** (`ShellOptions.docking`: `beside` | `over`). `beside` is the shell as it is: a docked
  group takes its width and the main area ends where it begins. `over`: the main area fills the shell's box and never
  changes size; the docked groups are opaque surfaces over its margins, the rail and the windows over them as now. Why
  both: an app whose content is framed (a chart, a document) loses nothing by sitting beside its panels, and one whose
  content is a scene (a camera that recentres) keeps its size, so a part opening never resizes the canvas or drops a
  frame. Why one option and not two shells: the layout value, its operations, save and restore are the same; only
  where the main area's box ends differs.
- **The free rectangle** (`ShellModel.free: ReadonlyState<Rect>`, and `freeInsets: ReadonlyState<Insets>`, its
  distance from each edge of the main area): the part of the main area no docked part covers. Computed in the model
  from the main area's size (`setArea`) and the layout's sizes and folds, never measured: headless it follows the same
  writes (before the main area is measured, the unmeasured area). In `beside` it is the whole main area (insets 0). It
  changes once per layout write that moves an edge, never per frame of an unrelated drag. Why a state: what to do with
  it is the app's (a camera's centre slides to its middle, a document pads by its insets); the shell does not know what
  the content is.
- **Placed views share it** (D4): a view placed beside the content takes its part of the free rectangle; the content's
  share is `free` minus it (`contentRect`).
- **The content share's insets** (`ShellModel.contentInsets: ReadonlyState<StageInsets>`): the distances from the main
  area's edges to the content's rectangle merged with the content port's covers (the bands over it, the two bottom
  covers) and the stage's line and status row heights (`ShellModel.setChrome`, given by the stage), one value: the
  rectangle clear of every part and chrome, where a camera centres and a card lies; under `beside` the content port's insets; under `over` the docked parts
  and the panes beside the content are in it; under a kept replace (D4) the replacing view's. Why: every app merged
  `freeInsets`, `contentRect` and the port's covers by hand.
- **A stage's slot insets** (`ShellModel.stageInsets: ReadonlyState<StageInsets>`): `contentInsets` less the stage's own
  line and bottom row (`stageChrome`), the value a stage on the content takes as its `insets` (its slots inside the
  content's clear rectangle, its own chrome not counted twice), under `beside` and `over` alike. Why: under `over` a
  stage given its port's insets lays its chrome under the docked parts, and every app would merge the two by hand.
- **The press focuses the main area** (`over`, and `beside` by `focusOnPress`): a press on the main area that no
  element inside takes (the canvas, a box with nothing focusable) moves the focus to the main area's focusable group
  (the stage's canvas box when it is labelled, stage › 2), without scrolling. Why: keys the app binds to its content
  (Escape, the arrows) must reach it after a click on it.
- **The ground**: the main area's colour (the stage's background, stage › 2 Ink) paints the shell's box under the parts,
  so no other colour shows past a part as it slides.
- **Pointer**: in `over`, the shell's layout box takes no pointer except its parts (groups, splitters, edges, headers,
  windows, the rail); the main area under it takes the rest.

- **A pane as long as its content across its side** (`region.across: 'content'`, the view's): a pane beside the content
  alone along its side is laid out at its header and content's length at the side's start, the rest of the side the
  content's (under `over` the content shows and takes the pointer there; under `beside` the ground); the rectangles
  still count the whole side. The person keeps a length by the pane's bar at its free end (one undo step, saved), and a
  double-click fits it again. Why: a square plot beside a tall content left an empty surface over it. Rejected: the pane
  laid over the content (that is the over view: one at a time, no splitter, no pane menu), the app sizing the pane
  across (no such size; every app would measure what the layout can lay out), fitted by default (a list that follows its
  pane would shrink to its first rows).

### D2. Folding in place

- **A fold is a state of a docked group** (`GroupNode.fold?: { by: 'person' | 'part' }`, the existing `collapsed`
  folding it). Folded **to its edge** when the group is a column at a side of the shell (the left or the right home,
  the rail's column), **to its header** when it is a lower group or the bottom home (D5); the shell picks the kind from
  where the group is, so a moved group folds the way its new place does.
- **Two kinds of fold, by who made it.** `person`: the person folded it (its header's fold button, its key, a press on
  the open tab); it unfolds only on the person's explicit act (a press on its edge or header, its key, a command) or
  `reveal`. `part`: the app folded it because it had nothing to show (`rest(group)`); it unfolds at `wake(group)` (its
  content came back) and at every explicit act. Why: a part that unfolds itself under the person's hand after they
  folded it moves the layout without a gesture of theirs; one that waits for the person after it only rested hides
  what came back.
- **How far a fold reaches, by who made it**. A rest is its group's own: a side column's head the part
  rested folds alone, the groups under it open (the left head to its header, the right head to the rail, which is its
  strip, so nothing is drawn twice). The person's fold of a head folds the column, as does the shell's own fold for the
  main area's room (`{ by: 'shell' }`, the crowded rule's: never saved, never unfolded by an app's `wake`). A column
  with nothing open folds whole. Why: a rest says a part has nothing to show now, true of its group and not of the
  groups under it; an app with a mode that quiets one part kept a head open to keep the part under it. The person's
  fold of a rested head over an open group becomes theirs, and the column folds. Rejected: an option on the call
  (`rest(group, { alone })`): a rest that folds groups with something to show is never what a part means.
- **Operations** (named for what happens): `fold(group)` (by the person; from open only); `unfold(group, ref?)` (shows
  `ref` in it, unfolding its column too when the group is under a folded one); `rest(group)` and `wake(group)` (the
  part's own); `reveal(ref)` (an action needs this view: it comes back if hidden, its group unfolds whoever folded it,
  it becomes the active view; a view in a window raises); `toggleFold(group)`.
- **What a folded group draws: as little as it can, never twice** (the main area is the centrepiece: a fold gives it
  back its room and never adds a control that is already there):
  - **The right column folds into the rail**: the rail is its edge already; folded, only the rail shows, its buttons
    the column's views. Never a second strip beside the rail. Why: a 28 px strip beside the rail repeated its buttons
    (gate 0b, the authors: "the "fold right" composes very weirdly").
  - **The left column folds to its edge**: a strip 28 px wide (`--msui-shell-edge`, styles › 8.1) at the shell's left: a
    vertical `toolbar` of its views' icon buttons, each with its `badge` (D5) and its title as the tip; its lower
    groups' views too, a hairline between groups.
  - **The bottom group folds to one button**, never a band across the main area (`ShellOptions.bottomFold`): the
    group's icon (`panel-bottom`, or its active view's) with the sum of its views' badges (a text badge counts 1) and
    their titles in its tip ("Notes · Output, 5");
    a press unfolds it on the view shown last. Where (configurable, both played at gate 0b): `rail` (default: a button
    in the rail's foot section; the rail is where every folded thing lives, and nothing lies over the main area) or
    `handle` (a small tab at the main area's bottom edge, 8 px in from the group's start, drawn as the toolbar line's
    raised pill in the stage's ink). Why: the authors:
    "for the bottom fold .. should this collapse into a single icon instead? basically i would like the "canvas" to be
    the "centerpiece" of the app".
  - **A lower group in a column folds to its 32 px header** (its tabs and a fold button), inside its column.
  - A press on an edge's empty part or a header's unfolds it. Only in desktop; compact has the sheet (shell › 3.7).
- **The header's order**: the title (or tabs), the view's own actions, ⋯ (the view's menu: Fold, Move…, Float, Dock
  …, Remove from layout, Reset location, Layouts ›, Reset layout; D11), then the fold button **last**, at the header's
  outer end, where a ✕ is in every frame and window (shell › 3.1). Why: the authors, at gate 0b: "should the ... menu be to the left and "collapse" is
  the "last" thing?"; one place for the button that puts a part away.
- **✕ and fold, two acts**: ✕ is the open view's (docking L2's one close rule; none on a view the person cannot
  remove, `removable: false`): it hides that view where it is, its
  place kept, in every group, the rail's too (✕ never folds); a group whose views
  are all hidden draws nothing. Folding is the group's: the fold button, ⋯'s Fold, a press on the open view's rail
  button (the rail as now, shell › 3.2), its key. **Put back** rows for the hidden views are in a "Put back ›"
  submenu of every ⋯ and the rail's button menu, and a command each (`view.show` with the ref); while a hidden view
  has no frame showing whose ⋯ could put it back, a Put back button shows in the rail's foot (the main area's top
  right without a rail), so a hidden view is always one press from coming back. Why: closing a view by its header lost it for good
  in one place and folded it in another (gate 0b, the authors). The end is ⋯, ✕, then the fold button last (the authors at gate 0b: "collapse" last; agreed at slice-1's look), both on a
  group of one view.
- **Saved**: the fold's `by` is part of the layout (`ShellLayout`'s version moves: a stored layout of the earlier
  version is refused and the default taken, as shell › 2 Persistence says).

### D3. The toolbar line

- **One line over the main area** (`ToolbarLine`, `stage/`), in the stage's `toolbar` slot (D6): 36 px
  (`--msui-stage-line`), `--msui-stage-edge` in from the free rectangle's top, left and right edges, so it follows the
  parts as they fold. Its segments in one order: the **chip** (a state the app sets: a word and Done, the existing
  `ToolChip`'s pill, never cut), the **tool** segment (the app's tools as a toggle group, the active one pressed, one
  that cannot run greyed with its reason), the **options** segment (the active tool's fields, or the app's options
  when no tool is active), and the **view** segment at the end (buttons, menus or both).
- **Items yield by priority, never a second line** (`lineFit`, pure, over measured widths): each item of the line has a
  `priority` (a number, higher yields later) and a ladder of `forms`: `full` (icon and words, or a field at its width),
  `icon` (icon only, its words the tip), `menu` (a row of its segment's ⋯ or of the line's one menu). While the line
  does not fit, the item with the lowest priority that has a next form takes it; ties go to the later item. The
  segments stay the line's order and grouping. The defaults keep the line's order without priorities: option fields
  (10) under ⋯ first, view items (20) to `icon` then to the View menu (`viewMenuBelow` still sends the view items
  that carry no priority of their own to its menu below its width; with priorities the fit alone decides), tools (30) to one menu; the chip never yields. Widths are the items' own, each form measured once
  and kept, read once a layout write or a resize, never a frame. Why by item: an app keeps its most used items longest
  at every width, across segments (the ribbon's group reduction).
- **An activity after the tools** (`ToolbarLine.activity?: LineActivity`): one item the app owns, drawn after the tool
  segment only while it holds something (`when`, a state), its width taken from the subject, so the tools and the view
  keep the line's edges as it comes and goes. It never yields but to its `narrow` form (its icons), a step of the fit
  at its priority (default 40, after the tools fold). Why after the tools: it is what a tool left the person in, read
  beside it; before them, the tools would move as it comes and goes.
- **Tool groups** (`tools` takes groups `{ id, label, tools }`): drawn with the toolbar's separators; folded to one
  menu, the groups are its sections.
- **The subject** (`ToolbarLine.subject?: LineSubject`): one item at the start of the options segment, with a
  `minWidth` (default 120 px) and no maximum: it takes the width the other items' current forms leave. Its content is
  the selection bar's (`count`, `label`, `focus`, `clear`, `actions`, `onMore`), both drawn by one part
  (`SelectionSummary`, `status/`) that has no surface of its own and takes its host's button size
  (`--msui-button-height`: the line's 28 px, the bar's 24 px) and type (`size`: the line's `sm`, the bar's `md`). Inside, the bar's fit: actions drop their words, then the
  label cuts in the middle keeping its head and the count; its priority (default 25) decides when it falls to
  `minWidth`, then to its `icon` form (the count a badge on one button, its menu the actions).
- **A middle cut** (`CutText`, `cut: 'end' | 'middle'`, `components/cut-text/`): the end cut is CSS's ellipsis; the
  middle cut is measured by `measureText(text, token)` (`styles/measure.ts`: one canvas 2D context, widths cached per
  token and string, at most 2,000 entries; headless, a per-token average advance), the longest head and tail that fit
  around "…", the head kept whole up to `keep` characters, a 2 px slack; the whole text in the tip (styles › 10's cut
  text). Why measured: CSS has no middle cut; a long name keeps both its ends (window titles, breadcrumbs).
- **Compact keeps four**: under `StageModel.compact`, the items with `keep: 'compact'` stay (by default the activity
  narrow, the active tool, the subject in its icon form with its ⋯) and the rest go to the view's one menu; with
  neither activity nor subject, the line is one menu whose face is the active tool's icon (the tools as a choice, then
  the options, then the view rows).
- **Idle hide** (`idleHideMs`, default off): with no pointer move or key over the stage for that long, the segments
  fade and take no pointer; `:focus-within` and any move bring them back. Off under reduced motion's fade (they show).
- **The corner toolbar stays** (`StageToolbar`, stage › 3.2): an app picks the line, the corner, or both. Why: an app
  with a handful of view actions keeps a pill in its corner; one with tools and their options needs the line.

### D4. Views placed on the stage

- **Placements** (`StagePlacement`: `replace` | `beside` | `over` | `off`) of a view in the main area's region, one
  operation `place(ref, placement, side?)` on the shell model, over the region's existing operations: `beside` is
  `split(ref, side)` (side `right` | `left` | `bottom` | `top`, default the view's first); `replace` shows the view
  alone in the region with the content paused under it (the region's maximize of the view's pane); `over` lays the
  view over the content inside the free rectangle (a new region home, `over`: inset by `--msui-stage-edge`, the
  content dimmed by `--msui-stage-over-dim`); `off` closes it. At most one `over` and one `replace`: a new one ends the
  one before. Escape removes the `over` view (one rung of the ladder, keys K2, before Expand and a maximized pane), with
the focus on the page too when the shell was the last used. `over` and `replace` are drop targets too
  (docking L2's content compass) for a view whose placements allow them.
- **Refusals** (`ShellViewDef.placements?: { sides?: Side[]; refuse?: Partial<Record<StagePlacement, MaybeReactive<string | undefined>>> }`):
  `place` returns `{ ok: true, changed }` or `{ ok: false, reason }`; the reason is the app's words. A command for it,
  `view.place` (`shellCommands`), greys a refused row with its reason. Why: a view that cannot sit beside the content
  (too wide, a document lacking its data) says so where the person asked.
- **An over view as a card** (`placements.overFrame?: 'frame' | 'card'`, default `frame`): with `card` the over host
  draws the view's body on a raised card (the surface, its line and shadow) with no header and no ✕, centred in the
  content's rectangle clear of the line and the status row (`contentInsets`), at most `placements.cardMax` (default
  960 × 640 px), the content dimmed to 60 % behind it. Its name, menu and close are the line's over item. Escape removes
  it as it does a framed one. A property of the view, not of a `place` call: two calls never draw one view two ways.
  Why: a drawing over the content whose marks never mix with the content's, one line over both (the authors,
  2026-12-11).
- **The over view's item** (`overItem(shell, labels?)`, `shell/placement-items.ts`): one toolbar item for the view that
  is over (none without one): its icon and title (cut by its form), a press opening its menu (the placements by
  `placementRows`, then the view's own rows), a trailing ✕ placing it off ("Close <title>", `ShellLabels.closeOver`).
  For a framed view too; the app puts it where it wants, as `placementItem`. Its face is the view's drag handle (docking
  L2: a drag from it moves the view, a press opens its menu). Why: the thing in focus puts its name and close on the
  shared bar, one line over both.
- **A replace that keeps the content's chrome** (`placements.replaceKeeps?: 'none' | 'chrome'`, default `none`): with
  `chrome`, `place(ref, 'replace')` draws the view in the content's share over the content's ground, the stage's line,
  its status row and its bands kept over it (the content's picture paused under it, its chrome live); the content pane
  is not maximized away. Escape and `off` give the content back. A property of the view, not a placement of its own.
  Why: a view put in the canvas's place keeps the line and the strips the person works with.
- **A grid over the free rectangle** (`arrangeGrid`, `grid(refs, shape)`): under `over` the cells are even over the
  free rectangle (the docked parts' share left out), not the main area; `grid(refs, '2x1' | '1x2' | '2x2')` places the
  views as the cells in one call and one undo step, the content first. Each cell a stage of its own, composed by the
  app. Why: a 2 × 2 made over the main area came out unequal under `over`.
- **A placed view's size by side** (`region.size?: RegionSize | Partial<Record<StageSide, RegionSize>>`, a `RegionSize`
  px as a number or a share of the free rectangle along that side as a string, `'40%'`): a side's size where given,
  else the one size, else 40 %. Why: a view short below and wide at the right, a share that follows the window.
- **A view's handle** (`viewHandle(el, ref)`, or `data-msui-view-handle` on an element the app draws): a drag from it
  past the slop starts the shell's drag of that view (docking L2's compass, Over and In place among the targets); a
  press without a drag opens the view's places as a menu (`placementRows`). Why: a view drawn by the app (a grip in a
  body, a chip on the line) moves as one the shell frames.
- **A view's first placement** (`placements.first?: StagePlacement`): the placement a press of its `placementItem` (and
  `pressTarget`) takes first, then its others in the order beside, over, replace. Why: a view whose first place is
  over.
- **A docked home** (`placements.home?: true`): a placed view keeps its tab's place in the group it lives in (where
  the person last put it, docking L2's "home follows a move"; else its def's `home`); `place(ref, 'home')`, `off` and
  its pane's ✕ return it to that tab at its `order`, shown; while it is placed, its group shows the
  next view. Why: a part that lives in a column and is taken out over or beside the content goes back where it was.
- **Motion** (styles › 7.1): to or from `off`, a cut; into or out of `over`, a fade (`--msui-motion-base`); between
  `beside` and `replace`, a slide; under reduced motion, a fade at most. The panes still show and hide at once where
  shell › 2.1 says (maximize); a placement's motion is the placed view's, never every pane's.
- **Linked panes** (`PaneLinks`, `shell/pane-map.ts`, app side, DOM-free): sets of pane ids the app keeps in step
  (`link(a, b)`, `unlink(pane)`, `linked(pane)`); the shell draws a link mark on a linked pane's header and offers
  Link and Unlink in the pane menu; what is kept in step (a camera, a selection, a range) is the app's. Why: the shell
  knows panes, not what they show.
- **The stage's views and the toolbar**: `placementItem(shell, ref, labels)` makes the view segment's item for one
  view: a press toggles it (off to its last placement, else off), its menu offers the placements as a choice with
  refused rows greyed. `paneToggle(shell, ref)` makes an item pressed while a view shows (a toolbar part bound to a
  pane).

### D5. Homes at the left, the right and the bottom

- **Three named homes** (`home: 'left' | 'right' | 'bottom'`, beside a group id as now): `left`, a column at the shell's
  left edge; `right`, the column at the right (the rail's, as now); `bottom`, a group under the main area spanning it
  between the columns (not under them). A home that is not there is made at its side, `ShellOptions.sizes[home]` px
  (defaults: left and right `DefaultColumnSize` 340, bottom `DefaultBottomSize` 180).
- **Badges** (`ShellViewDef.badge?: ReadonlyState<number | string | undefined>`): a count or a short mark on the view's
  tab, its rail button and its edge button; a number is read out with the title ("Issues, 3"). Why a field: a count
  parsed from a title breaks on translated titles.
- **The bottom group folds to one button** (D2: in the rail's foot, or a handle); its tabs are in its views' `order`; a view with `visible` false
  leaves it and comes back at its place.

### D6. The stage's chrome slots

- **The slots, one line each** (`Stage`): `toolbar` (the line, D3), `top` (under the line, the main area's width: a
  bar an app shows while something waits on the person), `lead` (top left, under `top`), `topRight` (stage › 2's
  column), the bottom row (`status`, the `row` slots, `corner`), `overlays`. Each slot is one line that yields by
  cutting (`overflow: clip`, its text with an ellipsis and whole on hover, components C1), never by overlapping or
  wrapping, in an order per line (the bottom row: `status`, then the `row` slots; the top: `lead` before `top`);
  `corner`, `toolbar`'s chip and the hover label never yield, and `topRight` never cuts: it scrolls in its own column
  (stage › 2). `lead` is a column of lines: its items stack, each one line that cuts on its own (an app's bars under
  each other, GATE 2). Why per line: slots on different lines never compete for the same width.
- **Offsets by the free rectangle and what is placed**: every slot keeps to the content's rectangle (`contentRect`,
  D1, D4) through the stage's `insets` on all four edges (stage › 2's bottom insets, widened to `{ top, right, bottom,
  left }`). Why: chrome over a docked part or a placed view would be under it.
- **A marks layer** (`Stage.marks`): a slot over the canvas and under every chrome slot, the content's rectangle wide
  (the stage's insets apply), taking no pointer unless a mark sets `data-msui-hit`; for what an act draws on the
  picture (a crop frame, a scale bar, labels at points). Its children and where a mark lies on the picture are the
  app's. Why not `overlays`: it lies over the line and takes the pointer by its children.
- **A press keeps the key context**: a press on the canvas focuses the canvas's group (named by `canvasLabel`) by D1's
  one rule, `focusOnPress` (on under `over`, an app's choice under `beside`; a focus the content's own handlers moved
  stays theirs), never by a second handler in the stage; a press elsewhere in the stage leaves the focus where it is.
- **Corner stacks** (`CornerStack`, `stage/`): a corner's contributed parts stacked after its own chrome, at most
  `max` shown (a state: the app gives 1 while compact), the rest behind "N more" and back with "Fewer"
  (`StageLabels.more(n)`, `fewer`); each part's own `when` decides whether it counts.
- **The hover relay** (`relayHover(from, stage)`): pointer moves over an element outside the stage (a band above it)
  drive the stage's hover label, at most once a frame, as stage › 3.1's `data-msui-hover-source` does inside it.

### D7. Views registered after mount

`registerViews` after the first render places each view at its home by `order` among the views there, and changes
nothing else: the group's active view stays, a folded group stays folded (its edge or header gains the button), a home
that is not there is made at its side (D5), never at the right by default. Shown, it opens as any view; it is the
active view when its home is new (nothing else to show there), never in an existing group. Why: a view a
part registers when its content first exists must not take the screen from what the person looks at.

**Contributions that come and go**: every contribution point takes a registration that returns its undo, or a
reactive list: the line's items and tool groups, the View menu's rows, bands, views and rail items. A module not
loaded registers nothing and draws nothing (never a greyed control); unloaded, its undo takes its contributions away.
Views, placements and modules are configurable and composed by the app, each with one default; shared state
(selection, hover, history, the address) is never configurable. Why: a module adds its controls only when it loads
(the authors, 2026-12-11).

**Contributions by state**: `order?: MaybeReactive<number>` as `visible` is; a change moves the view's tab and rail
button among its group's and nothing else (the active view, the fold, the sizes stay). A view whose `visible` turns
false leaves its group closed over its gap and comes back at its place, its fold, size and body (its scroll) kept.
Why: parts that come and go with what is open come back in the same slot.

### D8. Sections that say how many rows they draw

`ShellSection.count?: ReadonlyState<number>`: how many rows the section draws now. `SectionList` shows its slot's
`empty` line (a prop, the app's words) when every section that shows says 0; a section without `count` counts as
drawing. Why: one view collecting other owners' rows needs one empty line, not one per owner.

### D9. Keeping the layout and its contributions

- **The keeper** (`keepLayout(shell, store, { debounceMs, onError, timers })`, `shell/keep.ts`): `store` is a port
  (`{ read(): unknown; write(value: unknown): void | Promise<void> }`); the keeper restores from it once, writes
  `shell.save()` `debounceMs` (default 150) after the last layout write, and has `pending`, `flush()` and `dispose()`;
  a read or write of the port that throws or rejects goes to `onError`, said and not lost, and the next layout write
  tries again. Why: every app wrote the same debounce around `save`. The layout is a preference of the person, not part of
  what they view: the port is the app's preference storage, never a saved session or snapshot of the content. Why: a
  shared session opens in the receiver's own layout.
- **A window's place is kept** (`ShellLayout.places?: Record<ref, Rect>`): a view's last window rectangle, saved with
  the layout (not only for this visit, shell › 2 Window geometry), unless `remember` is false. **A free corner**
  (`freeCorner(area, size, occupied, { inset, top })`, `layout.ts`): the first corner, top right then top left, bottom
  left, bottom right, that no occupied corner takes, under a top inset (a band). Window placement with no kept place
  uses it when the app gives `occupied` (`ShellOptions.windowCorners`). A bad entry in a stored layout's `places` is
  dropped and the layout kept: a window's place is secondary to the layout.
- **A conditional view gives way to the one before**: when the active view of a group becomes absent (`visible` false),
  the group shows the view it showed before it that is still there (a short history per group, kept for the session),
  else its first; a folded group stays folded.
- **A lazy view** (`lazyView(load, { what, labels })`, `shell/view-frame.tsx`): a renderer loaded on its first show; a
  failed load draws one line in the view ("<what> could not load", `ShellLabels.loadFailed`) with a Retry, and the app
  goes on.
- **Ordered contributions** (`ordered(entries, order, { rest: RestMarker })`, `overridden(entries, overrides)`,
  `shell/contributions.ts`): an id list where a rest marker stands for the others in their own order, an unknown id
  or a second rest marker refused with a reason; an override `null` removes an entry, an object patches it keeping its
  id, and an override of an unknown id is ignored (a part registered late, D7, may be overridden before it exists). For views, rail items, sections and toolbar items alike. `@molstar/core` is checked first for a fit
  (`data/util/`); none orders by an id list with a rest marker today: both stay in the
  shell until a second package needs them, then are proposed to core.

### D10. Bands: a part laid along an edge of the content

A **band** is a view laid along one edge of the content, over it or pushing it, as part of the stage rather than a
panel beside it: a strip of data that reads with the content (a track over a scene, a ruler, a colour bar, a timeline
under a chart). It is one concept for every edge and every app, in place of the region's `top` home and its `TopMode`.

- **A placement** (D4's list gains it: `band`, with an `edge`: `top` | `bottom` | `left` | `right`): `place(ref,
  'band', edge)`. Several bands at one edge stack in their `order`, the first nearest the edge. A view says where it
  may lie (`placements.edges`, default `top` and `bottom`) and refuses the rest with its reason, as any placement.
- **Over or pushing** (`band.mode`: `over` | `push`, the view's default, the person's choice in its menu): `over` lays
  it on the content, its backdrop the content's colour fading out past its content over `--msui-stage-band-fade` (the
  stage's band, stage › 2), the faded part letting the pointer through; the free rectangle (D1) is inset by its
  content's extent, so the content centres beside it. `push` makes it a region pane at that edge (a split, its hairline,
  the content's box ending where it begins). Why both: a scene keeps its size under a track it reads with; a chart
  framed by its axes is pushed.
- **Stacking** (as played): at one edge, pushing bands lie nearer the edge than bands over the content; top and
  bottom bands take the full width, left and right ones the height between them; a pushing band keeps the canvas's
  colour and ink, with a hairline; a moved band goes last (farthest from the edge) in its new edge's stack.
- **Its size is its content's** (the fit): the band measures what it shows along its axis (`setFitter`, shell › 3.3)
  and takes it, at most `band.maxShare` of the whole main area (default 0.4, not of what other bands leave), the rest
  scrolling inside it; a kept size runs from one 24 px line up to that cap; a drag on its
  inner edge sets a size the person keeps (saved with the layout, D9's keeper), a double-click fits it again.
- **Little chrome**: no frame header and no title; at its end, on hover or focus, its fold and, when it has rows, its
  menu (Over or Push, Move to another edge, Nearer the edge, Hide: hidden in place, Put back returns it, docking L2;
  never Fold, the button beside it), also on a right-click; the view places them to line up with its content
  (`band.end`, px from the end corner). Why: a band reads as part of the content, not as a panel; the authors at
  GATE 2: "we don't need to be this verbose about the panel", "if we are showing the fold button, we don't need the
  fold in ...", and the button "aligned with the sequence bar".
- **Folded, it takes no room**: the content gets its height (or width) back, the free rectangle is not inset, and its
  24 px icon button (the view's `icon`, its title the tip, its menu on a right-click) joins one corner stack
  (`CornerStack`, D6) in the stage's chrome layer, over every band and its fade; the corner is the app's
  (`band.foldTo`, default the stage's top right), and the app's own parts in that corner stack with it, after the folded
  bands, in their order. Never gone. Why: the authors at gate 0b: a folded track "still taking vertical space", "same
  thing for horizontal space", then of buttons placed one per edge: "this needs to be a stackable area. and in general
  controllable by the app", "needs to be on top of" the fade.
- **A cap per edge** (`ShellOptions.band.maxOpen?: MaybeReactive<Partial<Record<Edge, number>>>`, default none): opening
  a band at an edge that shows `maxOpen` folds the one there opened first (by the session's order of opening);
  `place`'s result says it (`{ ok: true, changed, folded?: ViewRef[] }`); a lower cap folds the oldest at once. Why: the
  person asked for the new one; folding the oldest keeps both one press away (narrow browsers' tab strips).
- **A band's header** (`band.header?: BandHeader`, default none: the little chrome above): one 28 px line at the band's
  top: the view's icon and name, its words (`header.subtitle`, a state), the band's own controls
  (`header.controls()`, the view's), then at the right the edge's bands as one icon menu (every band that may lie at
  that edge, ticked while open; a row opens or folds it), the band's fold (to the header line, its body away) and its
  close (hidden in place, docking L2). With a header the end chrome's fold is not drawn and the folded form is the
  header line, not a corner button. Over a dark stage a band with a header keeps the surface's tone and ink, so its
  words read. Why: a strip's name and controls on one line at its top, its edge's strips in one
  menu (a genome browser's track headers).
- **Hover from a band**: the stage's hover label follows a pointer over a band (`relayHover`, D6), so what the band
  points at is labelled where the content's own hover is.
- **By drag** (docking): the content's compass gives each edge two guides: the inner one beside (a split, as now), the
  outer one a band at that edge (`DockTarget` `{ kind: 'band'; edge }`), each with its pictogram and label ("Band at the
  top"); a view that may not lie at that edge shows that guide greyed.

### D11. Resets and named layouts

A layout a person has arranged is work; putting it back is three operations, each one undo step (docking L2's
`undoLayout`), never a loss.

- **Reset layout** (`resetLayout()`, `view.reset-layout`, ⋯'s last row): every view at its place in the app's default
  layout, nothing hidden, no window. It is **undoable**: the status says "Layout reset" with Undo, and `undoLayout`
  puts the layout as it was back. Why: a reset clicked by mistake lost a whole arrangement at one press.
- **Reset location** (`resetLocation(ref)`, `view.reset-location`, in the view's menu: ⋯, a tab's or a rail button's
  right-click, a lone view's header): that view back at its place in the default layout, shown, the rest of the layout
  kept; into its home group when that group is there, else to its def's `home`. Greyed with its reason when the view is
  at its place. Why: one view dragged somewhere odd should not cost the rest (VS Code's Reset Location beside its Reset
  View Locations).
- **Named layouts** (`ShellOptions.layouts?: readonly { id; label; layout: ShellLayout }[]`, `applyLayout(id)`,
  `view.layouts`): the app's own arrangements ("Default", "Side by side", "Focus"), listed in ⋯'s Layouts › and the
  command menu; the first is the default, what Reset layout and Reset location return to (without `layouts`, the
  shell's own default). Each applied is one undo step; views a layout does not hold go to their homes (`restore`'s
  rule). The shell knows names and values only; which arrangements an app offers is the app's. Why: an app's preset
  layouts were its own command over `restore`; one list makes them every app's.
- **What a reset keeps**: the app's `docking` option, and views registered late at their homes (D7).
- **Not here**: layouts a person saves and names ("Save layout as…") need storage and a way to rename and delete
  them; `keepLayout` (D9) already keeps the current one. Added later on the same `layouts` list.
- **While `locked`**: none of them (no layout rows, docking L1).

## Defaults

- **`docking`**: `beside` (every app today). An app with a scene sets `over`.
- **Free rectangle**: in `over`, the main area less the open columns and the open bottom group; the toolbar line and
  chrome over it.
- **Folds**: the default layout folds nothing; a group the app rests shows its edge or header.
- **Edge**: 28 px, an icon button per view (24 px, a 16 px icon), the badge a pill at the button's top right
  (`--msui-shell-badge`, 14 px high, the accent), the title as the tip; light and dark as the docked surface.
- **Toolbar line**: 36 px, 8 px from the free rectangle's edges, the stage's ink; empty segments not drawn; nothing
  drawn while the app gives no items.
- **Placements**: `beside` the content at its first side, 40 % of the free rectangle's width (right, left) or height
  (top, bottom) unless the view gives `region.size`, sliding when it changes side; `over` inset 8 px, the content dimmed to 60 %.
- **Bottom group**: 180 px, its tabs in a 32 px header; folded, one 24 px button in the rail's foot (or a 24 px handle at
  the main area's bottom edge), the main area at full height.
- **Corner stacks**: `max` 2, "N more" a ghost button at the stack's end.
- **Layouts**: none given, the shell's default the one Reset layout returns to; Layouts › shown with two or more.
- **Bands**: at the top, `over`, the height of their content up to 0.4 of the main area, the backdrop fading over 8 px
  from 70 % of the canvas's colour (a hint of an edge, not a veil: the authors, "a lot more subtle");
  folded, a 24 px icon button in the top right corner stack (8 px in from the free rectangle, 4 apart), no room taken;
  its fold (and its menu when it has rows) showing on hover at the band's end, at the view's `band.end`.
- Empty: a shell with no views is the main area alone (as now). Crowded: three columns and a bottom group leave the
  main area at least `MinMainSize` (shell › 3.3), the toolbar line then at `one-menu`.

**Mock**: `Design/Mocks/Shell` in `packages/ui/core`'s Storybook, one story a gesture, on the package's public parts with a
stand-in canvas: `Docking` (the same layout `beside` and `over`, a part folded and unfolded, the free rectangle drawn
as an outline, the content's centre sliding), `Folds` (fold by hand, rest and wake, reveal, Remove and Put back, the
edge and the header), `ToolbarLine` (the three fits as the width changes), `Placements` (replace, beside on each side,
over, a refusal, Escape), `Homes` (a view registered late at the left and the bottom), `Slots` (each slot cut at a
narrow width, a corner stack with "N more"). **Precedent**: Figma's canvas under its panels; VS Code's folds.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `ShellOptions.docking` | `beside` | no app changes until it asks | `over` |
| `ShellOptions.focusOnPress` | on in `over`, off in `beside` | keys reach the content after a click | on, off |
| `ShellOptions.sizes` | left, right 340; bottom 180 | a column's and a strip's usual size | any px |
| `ShellOptions.bottomFold` | `rail` | every folded thing on the rail, nothing over the main area | `handle` |
| `--msui-shell-edge` | 28 px | an icon button and its inset | not built |
| `ToolbarLine.viewMenuBelow` | 800 px | the view segment's room beside tools and options | any px |
| line item `priority` | fields 10, view 20, subject 25, tools 30, activity 40 | the line's order without priorities | segment order only (rejected) |
| line item `forms` | fields `full, menu`; view `full, icon, menu`; tools `full, menu`; activity `full, narrow` | each kind's own steps | |
| `ToolbarLine.activity` | none | | |
| `LineSubject.minWidth` | 120 px | a count and a few characters each side of a middle cut | any px |
| `measureText`'s cache | 2,000 entries | a line, a breadcrumb, a legend | unbounded |
| `placements.overFrame` | `frame` | the over view as built | `card`; a `place` option (rejected) |
| `placements.cardMax` | 960 × 640 px | a drawing's room beside the content's edge | px |
| `placements.first` | beside, over, replace | the press order as built | any placement |
| `placements.drop` | `window` | a drop on the content's centre as built | `stage`: In place and Over on the compass |
| `placements.replaceKeeps` | `none` | the replace as built | `chrome` |
| `region.size` | one number | | by side |
| `ToolbarLine.idleHideMs` | off | a toolbar hiding by itself surprises | ms |
| `Stage` over dim (`--msui-stage-over-dim`) | 0.6 | the content stays readable under a view over it | 0..1 |
| `CornerStack.max` | 2 | a corner never covers the content | a state |
| `band.mode` | the view's (default `over`) | a band reads with the content | `push` |
| `band.maxShare` | 0.4 | a band never takes the content | 0..1 |
| `band.maxOpen` | none | | 2 at the top and bottom on a short screen (an app's) |
| `band.header` | none | the little chrome as built | a header |
| `keepLayout` `debounceMs` | 150 | one write after a drag | ms |
| placement motion | cut, fade, slide | styles › 7.1's vocabulary | reduced: fade |

## Rejected alternatives

- **A canvas layer the app mounts under the shell itself** (outside the shell's box): every app would measure the free
  rectangle again, and the focus and the ground would be every app's to get right.
- **Floating panels over the content in `over`** (no docking): a part over the content hides what it is about; the
  docked parts stay docked, only their ground changes.
- **A second docking model for the stage's placements**: the region already splits, maximizes and overlays (`top`);
  `place` is a name over those operations plus `over`.
- **A badge parsed from a view's title**: breaks with translated or counted titles.
- **Folding by visibility only** (`visible`): a fold keeps the place, the size and the button; absence does not.
- **The app's own toolbar line**: every dense app writes the fit and its measures again; **a flex layout with
  `flex-shrink` per item**: CSS cannot move an item into a menu or change its form; **a middle cut by CSS**: there is
  none.
- **A frameless over as a `place` option**: two calls could draw one view two ways; **its controls inside its body**:
  the body would draw the shell's rows.
- **A cap that refuses the band asked for**: the person asked for it.
- **Marks in `overlays`**: `overlays` lies over the line and takes the pointer by its children.

## Consequences

- **Amends** shell › 1 ("Docked is beside the main area" becomes one of two layouts), › 2 (homes, folds, `free`,
  `places`, `placements`, `badge`, late registration, the fold's `by` in the layout's version), › 2.1 (placements, the
  `over` home, `PaneLinks`), › 3.1 (the fold button), › 3.3 (edges and headers), › 3.6 (nothing), › 5; stage › 2 (the
  `toolbar` slot, four-edge insets, corner stacks, the hover relay), › 3.3 (the chip in the line); styles › 8.1 (the
  edge's and the line's sizes).
- **Parts added**: bands (the `band` placement, its fit, its fold, its guides), `ToolbarLine`, `CornerStack`, `keepLayout`, `freeCorner`, `lazyView`, `ordered`/`overridden`,
  `placementItem`, `paneToggle`, `relayHover`, `PaneLinks`.
- **Reconciled with Struct\*'s viewer** (each a lane; Struct\* composes the shared part, its defaults stay its own):
  its layout keeper becomes `keepLayout` with its settings group as the store and `freeCorner`; its conditional tabs
  become D9's fallback; its open list of panes uses `ShellModel.float`/`dock` and the kept places; `ordered`,
  `overridden` and `chunkView` become D9's; its corner overlays become `CornerStack`; its toolbar's overflow group and
  pane items become the toolbar's overflow block and `paneToggle`; its hover relay becomes `relayHover`; its `view.*`
  commands that duplicate `shellCommands` (back, expand, fullscreen, reset layout) are taken from `shellCommands`
  (Struct\*'s `view.set-layout` and `view.show-tabs` stay its own); its sequence band (a `top` view, its kept height, its fit at
  `maxShare` 0.4, its hover relay) becomes a band at the top. Struct\* keeps `docking: 'beside'` and its corner
  pill unless the authors move it (Tensions).
- **The line by items**: `lineFit` reads items' widths, `LineSizes` keeps the paddings; `SelectionBar` draws
  `SelectionSummary` in its frame, its behaviour unchanged; `CutText` and `measureText` are parts of their own; a line
  with only `tools`, `options` and `view` lays out as without priorities (a test at 13 widths). `ToolbarLine` is
  composed by the package's stories only: Struct\*'s and Seq\*'s viewers are untouched.
- **Over, in place, the grid, strips**: `OverHost` reads `overFrame`, `data-dimmed` only when framed; the region's
  replace has a second form; `PlaceResult` gains `folded`; `ShellLabels` gains `closeOver(title)` and the band header's
  labels; `arrangeGrid` reads the free rectangle under `over`. Struct\*'s placements, bands and grid under `beside` are
  unchanged (its tests).
- **Edge cases**: a lower group folded under a folded column reports folded and unfolds with it; a moved group folds
  as its new place does; `reveal` of a hidden view in a window raises the window; a placement asked before the main
  area is measured applies at its first size; a late view whose home is a folded group joins folded; a refused
  placement changes nothing; the free rectangle with every part folded is the main area less the edges.
- **Performance representatives**: a splitter drag in `over` writes the layout a frame and `free` once a frame at most,
  the main area's canvas never resized (a test: the main area's size unchanged across a fold); a fold's slide reads no
  layout per frame; `_test/free.quick.ts` (allocation, a drag's frame: 0 B warm).
- **Matrix cells** (§interaction-matrix): a docked part × fold, unfold, reveal, remove, put back; a stage view ×
  replace, beside, over, off, link; each a test that drives its gesture.

## Tensions

- **Which default.** `beside` keeps every app as it is; `over` is the better layout for a scene. Carried to the gate:
  whether the shell's default moves to `over` after Struct\*'s viewer has played it.
- **Struct\*'s look.** Struct\*'s designs dock beside and keep a corner pill; moving it onto `over` and the line is its
  authors' call, not this design's. The shared parts come first; Struct\* composes them as it is.
- **Two toolbars.** The line and the corner pill both stay; an app with both must not repeat an action in each.
- **Measured widths against a pure fit**: the fit stays pure over measured numbers, a measure read once a layout write.
- **A kept replace against a maximize**: the chrome is the content's, so the view is drawn in the content's share, not
  the region's whole; a frameless view's edge against the content: its body draws its own edge.

## Self-check

- Claim: one layout serves an app whose content is a scene and one whose content is framed, with nothing app-specific.
- Negated: the content needs to know what covers it (it cannot centre without the shell's help) — explained by `free`
  and `contentRect`; parts must move by themselves when content arrives — refused by D2's two kinds of fold.
- Inverse cases: unfold for fold, put back for remove, off for every placement, Fewer for N more, wake for rest; each
  built above.
- Carried: the default docking, Struct\*'s look.

## In the specs

| Decision | Where |
|---|---|
| D1 the main area beside or under the parts, the free rectangle | shell/model › 2.1 The main area's region: the split stage |
| D2 folding in place | shell/model › 2. The model |
| D3 the toolbar line | stage › 3.2 The toolbar |
| D4 views placed on the stage | shell/model › 2.1 The main area's region: the split stage |
| D5 the three homes and badges | shell/model › 2. The model |
| D6 the chrome slots | stage › 2. The stage |
| D7 views registered after mount | shell/model › 2. The model |
| D8 sections with a count | shell/model › 2. The model |
| D9 keeping the layout, lazy views, ordered contributions | shell/model › 2. The model |
| D10 bands along an edge of the content | shell/model › 2.1 The main area's region: the split stage |
| D3 items by priority, the activity, tool groups, the subject, compact keeps four | stage › 3.2 The toolbar › Items yield by priority |
| D3 the subject's shared summary | status › 2. The views › SelectionSummary |
| D3 a middle cut | styles › 10. Shared patterns › A middle cut |
| D1 the content share's insets | shell/model › 2.1 The main area's region › The content share's insets |
| D4 an over view as a card, its item, a kept replace, the grid, a size by side | shell/model › 2.1 The main area's region › An over view as a card |
| D6 a marks layer, a press keeps the key context | stage › 2. The stage › A marks layer |
| D7 contributions by state | shell/model › 2. The model › Contributions by state |
| D7 contributions that come and go | shell/model › 2. The model › Contributions that come and go |
| D4 a view's handle, its first placement, a docked home | shell/model › 2.1 The main area's region › A view's handle |
| D10 a cap per edge, a band's header | shell/model › 2.1 The main area's region › A band's header |
