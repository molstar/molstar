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
- **The press focuses the main area** (`over`, and `beside` by `focusOnPress`): a press on the main area that no
  element inside takes (the canvas, a box with nothing focusable) moves the focus to the main area's focusable group
  (the stage's canvas box when it is labelled, stage › 2), without scrolling. Why: keys the app binds to its content
  (Escape, the arrows) must reach it after a click on it.
- **The ground**: the main area's colour (the stage's background, stage › 2 Ink) paints the shell's box under the parts,
  so no other colour shows past a part as it slides.
- **Pointer**: in `over`, the shell's layout box takes no pointer except its parts (groups, splitters, edges, headers,
  windows, the rail); the main area under it takes the rest.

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
- **Overflow by rule, never a second line** (`fit`: `full` | `view-menu` | `one-menu`): the options segment shrinks
  first, its fields that do not fit going under its ⋯ by their declared widths; below `viewMenuBelow` (px of the free
  width, default 800) the view segment is one "View" menu; compact (`StageModel.compact`) the whole line is one menu
  whose face is the active tool's icon (the tools as a choice, then the options, then the view rows). The chip never
  yields. Measured once a layout write or a resize, not per frame.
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
the focus on the page too when the shell was the last used. `over` is a placement only, never a drop
  target (docking, L2): a drag onto the content's centre makes a window.
- **Refusals** (`ShellViewDef.placements?: { sides?: Side[]; refuse?: Partial<Record<StagePlacement, MaybeReactive<string | undefined>>> }`):
  `place` returns `{ ok: true, changed }` or `{ ok: false, reason }`; the reason is the app's words. A command for it,
  `view.place` (`shellCommands`), greys a refused row with its reason. Why: a view that cannot sit beside the content
  (too wide, a document lacking its data) says so where the person asked.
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

**Mock**: `Design/Mocks/Shell` in `packages/ui`'s Storybook, one story a gesture, on the package's public parts with a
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
| `ToolbarLine.idleHideMs` | off | a toolbar hiding by itself surprises | ms |
| `Stage` over dim (`--msui-stage-over-dim`) | 0.6 | the content stays readable under a view over it | 0..1 |
| `CornerStack.max` | 2 | a corner never covers the content | a state |
| `band.mode` | the view's (default `over`) | a band reads with the content | `push` |
| `band.maxShare` | 0.4 | a band never takes the content | 0..1 |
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
| D1 the main area beside or under the parts, the free rectangle | shell › 2.1 The main area's region: the split stage |
| D2 folding in place | shell › 2. The model |
| D3 the toolbar line | stage › 3.2 The toolbar |
| D4 views placed on the stage | shell › 2.1 The main area's region: the split stage |
| D5 the three homes and badges | shell › 2. The model |
| D6 the chrome slots | stage › 2. The stage |
| D7 views registered after mount | shell › 2. The model |
| D8 sections with a count | shell › 2. The model |
| D9 keeping the layout, lazy views, ordered contributions | shell › 2. The model |
| D10 bands along an edge of the content | shell › 2.1 The main area's region: the split stage |
