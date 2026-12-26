# Mol\* UI shell: the model

Part of the specification indexed in [README.md](README.md).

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
- **Sections without a shell**: `SectionList` reads its `ctx.shell` by a small port, `SectionSource` (`sections(slot)`,
  `sectionOpen`, `setSectionOpen`), which a `ShellModel` is. Why: a host that shows one view needs no shell to do so.
- **Lazy views** (`lazyView(load, { what, labels? })`, `view-host.ts`): a `ViewRenderer` whose `load` is asked at its
  first mount (the first show), once: what it gave is kept, so a second mount does not load. It shows as a lazy part
  does (styles §8.6), in the shell's words (`ShellLabels.loadFailed(what)`, `retry`, `pageUpdated(what)`, `reload`; the
  default words where a host mounts it without a shell); disposed before the load ends, nothing is mounted. Why: every
  app wrote its own lazy view.
- **Contributions** (`ordered`, `overridden`, the package's `contribution-order.ts`): what an app does to parts others
  contribute (views, rail items, sections, toolbar items; anything with an `id`). `ordered(entries, order, { rest })`
  puts the listed ids first in the list's order, the marker (`...`) standing for the others in their own order (the
  others last when the list has no marker); an unknown id, an id listed twice or a second marker is refused with a
  reason (`{ refused }`, else `{ entries }`). `overridden(entries, overrides)`: `null` removes an entry, an object
  patches it, its id kept; an id that is no entry is ignored, not refused (the entry may register later).
  `@molstar/core` has no id-list ordering with a rest marker (`data/util/` checked).
- **Rail items** (`RailItem`: an action, action §1, a command's read through the shell's `source`; `menu?()`, `group?`,
  `order?`, `priority?`, `caption?` in place of its key under the icon, `visible?`): app-wide tools on the rail that are
  no view (the theme, the command menu); `registerRailItems` returns its undo. An item with a `menu` and no `run` opens
  it on a press, beside the button (`openMenu`'s `beside`: its top at the button's, its bottom where it would leave the
  window), read anew each time (a choice marks the chosen row `on`). Never on hover: the pointer travels along the rail
  to other buttons, the hover is the tooltip's, and touch has none.
- **The app's own settings are at the bottom**: the theme (and the like: what changes the app, not the work) is an item
  with no `group`, so it sits in the rail's foot, under the foot views. **The command menu is in the corner**: an item
  with `corner`, the rail's last button, under its Hide button (the shell's bottom-right corner; it stays when the rail
  runs short). Why: one place in every app built on the shell, found without looking; the top of the rail is for the
  work.
- **A group** (`GroupNode`): views shown one at a time, its `active` one, `fold` (only its strip shows, and who folded
  it: `{ by: 'person' }`, the person's, unfolded by their explicit act or a show; `{ by: 'part' }`, its part's: it had
  nothing to show (`rest`), or is the right group placed before anything opened it: the rail shows its buttons; the
  default layout folds nothing at the left and the bottom, made open; `{ by: 'shell' }`, the shell's, for the main
  area's room (the crowded rule, §3.3), never saved: a stored one reads as open), a `size` in px along its parent split.
  Its strip is the rail (§3.2) or a row of labelled tabs (§3.3). Why `by`: a part that wakes must not unfold what the
  person folded under their hand.
- **Folds** (`folds.ts`, pure; the model's methods write them): what a fold folds is read from where the group is
  (`foldPlace`), so a moved group folds as its new place does: the **head** of an edge container (its first group toward
  the shell's edge; the right one the rail's group) folded by the person or the shell folds the container whole, its
  other groups folded with it (`isFolded`, `foldsContainer`); **a rest is its group's own**: a side column's head its
  part rested folds alone, the groups under it as they were (the left head to its header, `foldedToHeader`; the right
  head draws nothing in the column, the rail its strip, none of its buttons selected); a side column with nothing open
  (its head rested or of only hidden views over a folded lower group) is folded whole too, drawn as its edge
  (`columnFolded`); a lower group in a side column folds to its header. The bottom's head folds its container by any
  fold (its one foldable group). Why a rest alone: a rest says the part has nothing to show now, which is true of its
  group, not of the groups under it. **Only a group with a fold place folds** (`fold-place.ts`): a group outside the
  edge containers (a custom home beside the main area), a bottom group beside the bottom's head, the region's groups and
  windows do not; `fold` and `setFold` leave them as they are and `normalize` takes a fold off them (a stored layout
  too). Why: such a fold left a sliver nothing named. A group that folds always leaves its edge, the rail, its header or
  its button (§3.3). `fold(group)`, the person's, from open only (a head rested alone over an open group of its column:
  the fold becomes the person's, the column folds); `unfold(group, ref?)`, whoever folded it, its column too when it is
  under a folded head, `ref` then shown in it; `toggleFold(group)`; `rest(group)`, the part's (an open group folds
  `by: 'part'`); `wake(group)` unfolds only what its part folded (never the person's or the shell's); `reveal(ref)`, an
  action needs the view: it is `show` (back if hidden, its group and column unfolded whoever folded them, active, a
  window raised). A move by the person is an explicit act: the group and column it lands in unfold (`MoveRules.person`);
  an app's move keeps the fold, the view getting its button there. Each takes `ActOptions` (a fold is a step of the
  person's undo, not refused while locked: visibility). Why rest and wake apart from fold: a part that unfolds itself
  under the person's hand moves the layout without a gesture of theirs.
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
  `unchanged` (onto its own place, whether or not it was the active one there: the layouts compared by shape, ids aside;
  a hidden view placed where it lies shows, which is a change). A group a move makes keeps the id of the group its view
  leaves when that was its one view and it lands in the same edge container. Why: the edges' well-known ids (`right`,
  `left`) stay, so a later view at that home joins its group rather than making a second one.
  `moveGroup(layout, group, target, rules)`: every view of a group in order, its active view kept, its hidden ones
  hidden, refused onto itself. The model's `move` and `moveGroup` write it through the one layout write and answer the
  refusal; `dock`, `float`, `split`, `merge`, `splitBelow`, `moveInColumn` build a target and go through it (`dock` into
  a group that is not there makes it, with its id, `placeAtHome`); `show`'s `target` is a move too (refused, the view
  shows where it is or at home). A band (§2.1, Bands) is a target too (`{ kind: 'band', edge }`), checked as a move into
  the region. Why: a drag, a menu row, a command and an app's call end in one checked operation on one value.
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
- **Who did it** (`onChange(fn)`, `layout-changes.ts`): every change of the layout is told with its `by`: `person`,
  `app` (an operation that says no one), `hold:<name>` (as the hold begins and as it lets go), `restore`, `fit` (the
  shell fitting what shows: its width or the main area's size, a view that shows on a condition). One change an act, at
  its end, `previous` the layout before it: an act's steps on the way are never told, and one inside another is the
  outer one's (`act(options, fn)`: several operations as one, a window's views closed). A change only of what is kept (a
  view closed that a hold hides) is told too, `layout` the same value: a reader that stores the layout writes it. A
  listener that writes is told after every listener heard the change before. Every way in says it: a control, a key, a
  command (its `origin`), a drag (each of its writes; the undo step at its end), a press that raises a window.
  `ActOptions.under: 'app'`: the person's act through the app's own control is said as theirs under the app's rules (no
  lock, no chosen views, no undo step). Why: a panel closed by the person is remembered and one a tour hid is not; a
  reader of the bare layout cannot tell them, nor a move's steps from a close.
- **Holds** (`hold(name, change, { owner, signal })`, `holds.ts`, `shell-holds.ts`): the layout changed for a while.
  `change` is a function of the layout value; `release()` gives back what it changed but what someone else, the person
  or the app, changed since. A layout is read as **parts** (the rail; a view's place, and whether it is hidden; a
  group's open view, fold and length; a docked size; a band's mode and fold; a window's rectangle): a hold claims the
  parts it changed, each with the value it wants; under them lies what each is without any hold. So several last at once
  and let go in any order, a part two want staying while either lasts; a part someone else writes is no hold's from then
  on (opened and closed again by the person, it stays closed). A shell's own fit takes nothing. **An operation that
  finds the layout as it asks because of a hold** (a view closed that it hides, a group folded that it folded) is asked
  of the layout without holds as well, in the one write every operation passes (`LayoutWrite`: a function of the layout
  it is given), so it stays as asked once the hold lets go. Views moved: the structure untouched since, it comes back
  whole; else each view goes back beside what was next to it. A fold a hold makes is the shell's (`by: 'shell'`); a part
  that rests or wakes under it is so once the hold lets go.
  - **Its end**: `release`, its `owner` (a view) closed, hidden or gone, its `signal` aborted, or another hold of its
    name (in one change). An owner that is not there, and a `change` that throws, hold nothing.
  - **Never kept**: `save` (a window's kept rectangle too), the keeper and the undo steps have the layout without holds
    (`unheld`, one value while nothing of it changes), and a hold is no undo step. A `restore` or an undo is put under
    what is held, the sizes fitted to the shell after; the person's act that took a part from a hold is a step, and its
    undo holds the part again. A whole layout chosen (`applyLayout`, `resetLayout`) is written as it is: every hold lets
    go of what it had.
  - Why: a mode, a tour or a focus that hides panels has one way back, which never undoes what the person did meanwhile.
    Why parts, not the layout before: a layout put back whole loses the person's changes, and two holds could end in one
    order only.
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
  for Put back; on demand or with `remember: false` it leaves); any other on-demand view keeps its rule (below). Why: a
  view closed in one place came back and in another was lost for good.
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
- **Window geometry** (`layout-geometry.ts`, `view-placement.ts`): a new window opens at its last rectangle (A place
  kept, below), else beside `anchorRect` (to its left, top level with it, 8 px apart; without room, below it), else
  cascaded from the free rectangle's top-left (16 px in, 24 px a step, inside it while it has the room); embedded, at
  0.8 of its size; at least its `minSize`. Every layout write fits every window (`#fitWindows`): at least its views'
  `minSize`, then clamped (`clampRect`): no larger than the main area and inside it (the area wins over `minSize`).
  Before the main area is measured (headless), windows are placed in `UnmeasuredArea` (1200 × 800). Why: a window's
  header stays reachable however the shell shrinks. `cornerRect(area, size, corner, inset)` places one at a corner of
  the main area, `inset` px in (a plot floated at the stage's top right), clamped the same. **A free corner**
  (`freeCorner(area, size, occupied, { inset, within })`): the first corner of `within` (default the whole main area),
  top right, top left, bottom left, bottom right, that nothing in `occupied` takes (a corner by name, a rectangle it
  would overlap), `inset` px in (default `WindowMargin`); undefined when all four are taken.
  `ShellOptions.windowCorners` (`occupied()`, `inset`) makes a new window with no kept place and no anchor use the
  corners of the free rectangle (§2.1: below the bands, beside the docked parts in `over`), the open windows taking
  theirs, else (all four taken too) it cascades there. Why: an app with parts over its content opened windows under
  them.
- **A place kept** (`ShellLayout.places`: ref → `KeptPlace` `{ floating?, rect?, edge?, mode?, at?, size? }`;
  `view-places.ts`): where a view was left, part of the layout. Written by the move or the close that takes it from a
  window (its rectangle, `floating`), docks it (`floating: false`, its rectangle kept) or takes it out of a band (its
  edge, mode, order there and kept size; a fitted band no size), and by `save()` for the open windows' views and the
  on-demand ones it leaves out; never what a hold made of it, never for a view whose `remember` is false. Read as a view
  opens: any window at its rectangle; a band shown at its home where it was (at its view's first edge once the view does
  not take that one; `at` counts the bands left there too, so several come back in their order however they closed);
  **an on-demand view where it was left**, in a window or docked, whatever its home. **Only a reset forgets places**
  (the reset's undo brings them back): a named layout's own win, the others stay; an undo gives back the ones its step
  changed, what was remembered since stays. A `restore` is another layout: its places are its own. Of instances
  (`id#key`) the last `MaxInstancePlaces` (32) are kept. Why bounded: an instance closed may be shown again by its key,
  and the shell never learns that it will not. A stored entry of a wrong shape is dropped (the layout and the other
  entries are kept); a rectangle alone reads as `{ rect }`. Why: every app with plots kept where each was beside the
  layout, and had to follow resets and undos to keep the two together.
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
  last change that is no hold's; `pending`, `flush()` (writes what waits now), `dispose()` (what waits is dropped). A
  failed write goes to `onError` and the next layout write tries again. Why: every app wrote the same debounce around
  `save`; where the value lives stays the app's. The debounce waits on `timers` when given (a host's clock or a test's),
  else the global ones: a host that runs its other waits on its own clock keeps the layout's write on it too.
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
  shown, the places kept forgotten. The person's is one undo step (never a clear of the steps), refused while locked
  (`layoutLocked`) and when nothing would change (`unchanged`). Reset and restore also drop a grid asked for before the
  main area was measured, and what was kept for refs they leave out (subjects, focus, ports).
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
  right column's fold); a lower group folded to its header, or a head rested alone, moves no edge; a column whose views
  are all hidden, nothing. In a right-to-left page the docked tree lies mirrored, so its left column covers the right
  edge (`setArea`'s `rtl`, read with each measure of the main area and as a `dir` in the page changes). Every part
  folded: the main area less the edges. A new value only at a write that moves an edge (an unrelated write, a drag's
  frame keep the same object, 0 B a frame; a splitter's frame, which writes the layout, makes its two new values only,
  the tree read in place: `_test/free.quick.ts`). Why a state: what to do with it is the app's (a camera's centre slides
  to its middle, a document pads by its insets); the shell does not know what the content is.
- **The panes' rectangles** (`ShellModel.paneRects: ReadonlyState<ReadonlyMap<string, Rect>>`; `pane-rects.ts`): where
  each pane of the region lies, by `content` or the ref of the view it shows, in the main area's px, header and all (the
  content's pane under the bands over it: `contentRect` is what is clear). Computed from the region's tree and its box
  (the docked rectangle inside the pushing bands), never measured; a pane as long as its content across its side has the
  whole of its place; hidden panes and windows have none, a pane maximized in the region the whole box. A new map only
  when a pane moves, comes or goes; nothing computed by a write that keeps the tree. The region's left and right are the
  screen's in a right-to-left page too (its rows are laid left to right there), as every rectangle and band is. What
  draws over the whole main area, whatever its panes, is a part's `content` place (§2.2). Why: a line from one pane to
  another, or an overlay over a grid, measured the panes and followed each splitter by hand.
- **The corner** (`data-msui-shell-corner`: Put back, the rail's toggle, a part's `corner`) is the content's share's top
  right: past the bands (an open band's own fold and menu too, as the folded bands' stack), beside the panes; past the
  docked parts alone while a page or another pane maximized has the main area. The content is told its width
  (`PaneInsets.topRight`, in both insets below), so a stage's top line ends before it. Why a rule of place: in the main
  area's corner it lay on whatever was there, a ruler's last label, a pane's ✕, a stage's own top-right column.
- **The content share's insets** (`ShellModel.contentInsets: ReadonlyState<StageInsets>`;
  `setStageChrome({ top, bottom })`, given by the stage's `onStageChrome`, and its state `stageChrome`): from the
  content's own box (its pane in `beside`, the main area inside the pushing bands in `over`) to its rectangle clear of
  every part and chrome: the bands over it, in `over` the docked parts and the panes beside it, its port's two bottom
  covers (`bottomLeft`, `bottomRight`) and the corner's (`topRight`), the stage's line (`top`) and bottom row
  (`bottom`). Under `beside`, the content port's insets and the chrome; under a maximize as without it; under a kept
  replace the replacing view's (it lies in that rectangle). One value, a new one only when an edge moves. It is the
  clear rectangle for a camera and a card, not a stage's slot insets (next). Why: every app merged `freeInsets`,
  `contentRect` and the port's covers by hand to centre a camera.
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
  `--msui-stage-edge` (8), a card's surface (card §1) over the panes and the shell's chrome, under the windows
  (`OverHost`); the content dimmed to `--msui-stage-over-dim` (0.6); its ✕ places it off. A state of the model
  (`placements.over`), like the maximize: never a place in the layout value (a drop on the content's Over, §3.10, is a
  `place` call); the view placed over is hidden where it was, so shown again (Put back, `show`, an undo, a restore) it
  is back there and no longer over; `save()` writes it shown there (as a maximized view is saved shown;
  `placements.saved`), and a view flagged off (`visible` false) or unregistered is no longer over. Its body and what is
  kept for it (subject, port) stay while it is over (`ViewBodies`) and go when it leaves the placement for no place; a
  view open in a layer (a card, a page, a modal) placed over leaves the layer, so its body is drawn once. Why a state: a
  view over the content is a look at it for now, not an arrangement to keep; the stored layout stays one tree.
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
- **A pane as long as its content** (`region.across?: 'whole' | 'content'`, default `whole`; `acrossAxis`,
  `pane-across-bar.tsx`): with `content`, while the view is its pane's active view, the pane's node is laid out at its
  header and content's length across its side (its height at the left or right, its width at the top or bottom), at the
  side's start, at most the side's (`data-across`, the axis: laid out by the style, never measured; a view whose content
  follows its pane's height says `whole`). Only a pane beside the content alone along its side (its split holds the
  content; not split with another pane, not a grid's cell), not while a pane is maximized; anywhere else it takes what
  its split gives. The rest of the side is the content's: under `over` the content shows there and takes the pointer,
  under `beside` the region's ground. The rectangles (`free`, `contentRect`, the insets) still count the whole side.
  **The person keeps a length** (`GroupNode.across`, `resizeAcross(group, px | undefined)`): the pane's bar at its free
  end (a `separator`: a drag, one undo step; the arrows, 16 px, 64 with Shift), at least `MinAcrossSize` (56: a header
  and a row), at most the side's; a double-click on it fits again (`undefined`); saved with the layout. Its splitter
  along is as long as the pane. Why: a view short across (a square plot) left the rest of its pane an empty surface over
  the content; a property of the view, never of a `place` call, as `card`.
- **Its rows** (`placementRows`): Replace the content, Beside the content (right, left, bottom, top), Over the content,
  Off; the one it has checked, a refused one greyed with its reason. In Move to (§3.10: Beside the content › its sides,
  each a `place`; Replace and Over the content, not the one it has), in `view.place` (`shellCommands`: a row a placement
  and side for each view, a refused row's reason its description and its run blocked by it), and in a handle's menu; an
  app's own items take them too.
- **Where a press puts a view** (`placements.pressTarget(ref)`, `pressTargets(ref)`), for an app's own item that places
  it: its last placement when it is allowed now, else the first it allows: its first (`placements.first`, below),
  `beside` at its sides, its first side first, then `over`, then `replace`; every placement refused, the last one's
  reason, for the item to show. `pressTargets` is all it allows, in that order, for a move the refusals could not
  foresee (`place` answers with its reason: try the next). Why: a press never silently does nothing (a view refusing
  `beside`, its default).
- **Escape** (§4): one rung, the `over` view's: with a view over the content Escape places it off and stops there, the
  focus back on the content's group when it shows, else on what shows in its place (the maximized pane's first control),
  else the main area; then Expand, then a maximized pane (the shell's ladder, §4). With the focus on nothing (the body)
  the rung is heard too, in the shell last used (§4). `overRung(shell)` gives the rung to an app's own Escape ladder.
- **Motion** (styles §7.1; `followPlacements`, `motionOf`): only the placed view moves, after its placement is drawn: to
  or from `off` a cut, into or out of `over` a fade (`--msui-motion-base`), between `beside` and `replace` (or `beside`
  on another side) a slide from its side; under reduced motion a slide is a fade (and the tokens' durations are 0
  there). Marked on the view's box (`data-placement-motion`). The panes still show and hide at once (maximize).
- **The pane's label** (`PaneLabel`, `pane-label.tsx`): the app puts it in the lead of a pane's stage (stage §2), at its
  top left, as the toolbar line's block (stage §3.2). It says what the pane shows (`paneTitle`); its button's menu is
  the app's rows first (what the pane shows, as choices), then the rows it is given (`menu`: `paneMenu(shell, pane)`,
  Maximize first; for the content, or with none given, Maximize alone); a double click on the block beside the button
  fills the area with the pane and back (`toggleMaximize`). Why beside: on the button the first click opens the menu;
  the menu's Maximize is the keyboard's path. The shell draws no grid of panes for a stage: the region splits, grids and
  resizes them. One toolbar, the active pane's: the stage's `toolbarShown` from its port's `active`.

**An over view as a card** (`placements.card?: { at?, width?, height?, header? }`; `OverHost`): the view on a card (card
§2) in the content's rectangle clear of the stage's line and bottom row (`contentRect` less `stageChrome`, as
`contentInsets`), `--msui-stage-edge` in. Its size is px or a share of that rectangle, never past it (`CardSize`, 960 ×
640 px, by default). `at: 'center'` (default) dims what lies under it to `--msui-stage-over-dim`, by its room, not the
content (`data-dimmed` only with no card), so the line and the row stay as they are; at a corner the content is neither
dimmed nor covered outside the card, and a pick there reaches it. Its header and ✕ are a window's; `header: false` draws
the body alone, its name and close the app's, on its line. Escape removes it as it does one with no card, the focus back
on the content's group. A property of the view, never of a `place` call: two calls never draw one view two ways. Why: a
drawing over the content whose marks never mix with the content's, one line over both; a small view beside the content's
work needs the rest live.

- **An over view's name and close on a shared bar** are the app's: `placements.over` says which view, `paneTitle` its
  title, `placementRows` its menu, `place(ref, 'off')` its close; `viewHandle` makes the bar's button its handle
  (below). A card with `header: false` has none of its own, so its app gives these.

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
  what the docked parts and the pushing bands leave (not the main area); `grid(refs, '2x1' | '1x2' | '2x2')` (columns ×
  rows) places the content and `refs` as the cells in one call and one undo step, the content first, then `refs` in
  their order; every view of the panes beside the content not among them is closed (its background tabs too). Refused
  with its reason, nothing changed: a count of `refs` the shape does not take (one, or three for `2x2`: `gridViews`), a
  view refusing `beside`, a view it would close that may not be closed (its own `off` reason, or `removable: false` for
  the person). Each cell a stage of its own, composed by the app. Why: a 2 × 2 made over the main area came out unequal
  under `over`.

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

- **A view's first placement** (`placements.first`, `firstOf`): the placement a press takes first (`pressTarget`), a
  band at its first edge, then its others in the order beside (its sides), over, replace; default `beside`. Its last
  placement still comes back first once it had one. Why: a view whose first place is over (a drawing laid over the
  canvas), not beside.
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
  `show`. Closed or `off`, it is hidden in place; Put back returns it to its edge, its mode and kept size (a view on
  demand leaves the layout instead, its kept size remembered; one with `remember: false`, nothing of it). Why: the
  person's Hide must not lose a band for good. Placed `over`, it stays hidden in its band; placed `replace`, it leaves
  for a pane and its band is kept: placed `off` it goes back there (hidden), laid at that edge again its mode and kept
  size come back.
- **The order**: bands at one edge stack in the list's order, the first nearest the edge; a band moved to another edge
  goes last there (its mode kept, its kept size kept along the same axis); `bands.nearer(ref)` moves it one step nearer,
  past a band of its own mode only (pushing bands lie nearer the edge than those over the content, whatever the order),
  and Nearer the edge shows only where it can (`bands.nearest`).
- **Over or pushing** (`band.mode`: the view's default, `over` unless it says; the person's in its menu,
  `bands.setMode`): `over` lies on the content, its backdrop the content's colour at 70 % (`--msui-stage-color`) fading
  past its inner edge over `--msui-stage-band-fade` (8), the faded part taking no pointer; `push` is a pane at that
  edge, opaque in the content's colour, a hairline on its inner edge, the region (the content and the panes beside it)
  inside it: a frame around them all (`--msui-shell-push-*` on the main area, the region's inset: in `beside` the
  pushing insets, in `over` the bands' inner edges from the main area's). Where they lie is the model's
  (`bands.geometry`, `band-view.tsx` draws it), in both dockings: the pushing bands from the docked rectangle's edges,
  then the bands over the content from the edges of its pane inside them, so a band over the content never covers a pane
  beside it; at an edge in their order; top and bottom the box's whole width, the sides the height between. Why a frame:
  a strip that takes room (a track, a transport) belongs to every pane, and a header under it would not line up.
  `contentRect` is the content's pane less the bands over it (folded or hidden: none); the free rectangle (`free`,
  `freeInsets`) is the docked one less their insets. The shell's own layers keep to the docked parts
  (`--msui-shell-free-*`, `bands.dockedInsets`). Under a `replace` the content is away (paused under the view) and so
  are its bands and their stack, back when it ends. A layout write that moves no band computes no geometry
  (`_test/free.quick.ts`).
- **A bare band** (`band.bare`): no padding around the view, which draws from the band's edges and insets itself (a view
  that is part of the content: a track on its colour), nor a hairline: the view covers it, all but the room its end's
  buttons may have, where a stub of it would show. Why: an app took the padding off by reaching into the shell's
  elements.
- **Its size is its content's** (the fit): the view measures what its content takes across the edge (its frame at its
  own extent, one observer: `bands.setContent`, an input; before it, the view's `region.size`, else
  `DefaultBandSize` 96) and the band takes it, at most `band.maxShare` (`ShellOptions.band.maxShare`, 0.4) of the whole
  main area along it (not of what other bands leave; `bands.capOf`), the rest scrolling inside it (`ScrollArea`: down in
  a band across, across in an upright one, its bar in a gutter, the wheel going on at its end). A drag on its inner edge
  (a `separator`, the arrows by 16 px, 64 with Shift) sets a size the person keeps (`bands.setSize`: from one 24 px
  line, `MinBandSize`, up to the cap; written once a frame, the gesture one undo step); a double-click fits it again
  (`bands.fit`: a view that fits itself does, `setFitter`, else the kept size is forgotten). `resize(band's id, px)`
  keeps a size too. Along its edge the view takes the whole band: upright (left, right), its body's content is the
  band's height, a definite one (over or pushing alike), growing with a taller content (it scrolls with its padding).
  Why: a content of `height: 100%` (a bar standing upright) drew at no height.
- **Little chrome**: no frame header (its body the view's, `ViewPlacement` `band`); at its end (the right end across,
  the bottom end upright, `band.end` px in so it lines up with the view's content), past its inner edge, its fold
  (`foldBand`) and, while its menu has rows, its menu (⋯, `layoutMenu`): no title (the tips name the band), no box (each
  button its own see-through ground, the canvas's colour at 60 %), shown while the pointer is over the band or the focus
  is in it (`data-shown`), in the tab order. They wait, 800 ms at most (`BandChromeLingerMs`), for a pointer that left
  the band across its inner edge within 96 px of them, only while it comes nearer (and for a finger): the way to them
  may lead over the content, and a press there must never land on a button the pointer did not go to. **Where another
  band lies past the inner edge at its end** (a stack at one edge, a corner), or a pane's header does (a pushing band
  spans the panes), they have room of their own at the band's end instead (`chromeInside`), the content that much
  shorter: over no band's content, theirs or the other's, and no header. The folded bands' stack at that corner lies 24
  px further in, past them (`stackShift`): neither covers the other. Why past the edge: on the band it covered what the
  content ends with (a ruler's last label), and room kept for it would take the band's width for good. Why no title and
  no Fold row: the band reads as content; a label and a menu repeating the button beside it are noise. Its menu
  (`bandMenu`, on ⋯, a right-click anywhere on it, Shift+F10 or the menu key with the focus in it): Unfold (a folded
  band's button only); Over the content or Pushing it (a choice, `bandOver`, `bandPush`); Move to › its other edges
  (`bandEdge`, a refused one greyed with its reason); Nearer the edge (not for the nearest, `bands.nearest`); Hide (a
  view the person may remove: hidden in place); Put back ›. The layout rows only where the person may move it.
- **Folded, it takes no room** (`bands.fold(ref, folded)`, a visibility act: the person's while locked too, one undo
  step): the content gets its height (or width) back, the free rectangle is not inset by it, and its 24 px icon button
  (the view's `icon`, its title the tip, `unfoldBand` its name; a press unfolds it, its menu on a right-click or
  Shift+F10, Unfold first) joins one corner stack (`CornerStack`, corner-stack §1) at the app's corner of the content's
  share (`contentRect`) (`ShellOptions.band.foldTo`, default the top right; `bands.foldTo`), `--msui-stage-edge` in,
  over every band and its fade; the app's own parts (`ShellView`'s `bandCorner`) in it after the folded bands, in their
  order. Never gone: a folded band always has its button (past `max`, behind "N more"); folded with the focus in its
  body, the focus goes to that button once drawn (the app's place too), else to the "N more" it is behind, else (no
  stack: a pane maximized over the content) the main area (dom §7). With `band.foldTo: 'app'` the shell draws no stack:
  the app places `FoldedBands` (exported from `parts/bands`), say first in its stage's top-right column, so the buttons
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
  `paneStatus`, the commands); a region group's id is the layout's, not a pane's (`paneNode` maps a pane to it). Why:
  two kinds of id for one thing (a group id here, a ref there) were mixed up at every call site.
- **Pane port, layout to pane** (`PanePort`, `panePort(pane)`, one a pane; a view gets it as `ctx.pane`, the app's
  content as `main`'s `pane`): `id`; `status` (`PaneStatus`: `active`, `hovered`, `focused`, `maximized`, `several`:
  several panes show, not one alone or maximized; a group whose views are all flagged off or hidden is none), one state,
  told only when a field changes; `insets` (`PaneInsets`: how much of its bottom-left and bottom-right the shell's
  `over` chrome covers, for the pane in that corner of the main area of those that show, both for a pane shown alone;
  the content's `topRight`, the corner's; none in a window); and what a person does to it: `toggleMaximized`, `float`,
  `close`. **Pane to layout**: only `setTitle` (an instance's own title, "Stage D": frames, tabs and windows show it,
  `paneTitle`). **A reactive title**: `setTitle` takes a text or a `ReadonlyState<string>` it follows in place (a
  document's name, the selection's summary); a view calls it as it renders and gives the undo to its cleanup, so the
  title is the view's while it shows and the view's name (`title`) otherwise. The last set wins; an undo takes only its
  own back, by who set it, not by the text. Why: a view's title follows its model, and the heading's text changes with
  nothing redrawn. What a pane shows on its status or insets (its toolbar while active, a bottom bar kept clear) is the
  pane's. Hover and focus are the view's inputs (`setPaneHovered`, `setPaneFocused`), the `over` chrome's widths too
  (`setOverChrome`), fed by the region and by each window (and a window's pane maximized); headless they stay off. A
  splitter is the layout's: pressing, focusing or hovering it changes no pane (resizing is not choosing).
- **What a pane holds is the app's**: the app keeps its own entry a pane (a stage's model, a plugin), keyed by pane id;
  a shared toolbar acts on the entry of the shell's `activePane` and posts its result with the pane as the message's
  scope (status §1). The shell never stores a pane's content.
- **Layout**: `MainNode.root?`, the region's tree: groups and splits around the one `content` leaf (`ContentNode`, the
  app's `main` render). No tree: the content alone. `MainNode.bands?`: the bands (below, Bands). `mainNode`,
  `inRegion(group)` (a band's group too), `regionHas(node)`.
- **Invariants** (`normalize`, the main area's rule one level down): exactly one `content` in a region with a tree, none
  outside it, put back at the left when lost; the node holding it takes the rest; a tree that is only the content is
  none; panes are at least `MinPaneSize` (64: a strip above the content is a few rows, not a panel).
- **Sizes within the frame** (the region's box: the main area less what is docked over it and the pushing bands; every
  layout write: `setArea`, `resize`, `split`, `move`, a restore; `clampRegion` runs in `ShellModel`'s one write path,
  and again as the frame changes, what a band took of a pane given back with its room): in each split, the sized panes
  leave the one taking the rest its least (its even share of the room, at most `MinMainSize`); over it, the pane being
  resized (and its grid peers) gives way first, then the rest shrink in proportion, each at least `MinPaneSize`. Why: a
  main area made smaller must not squeeze the content to nothing; a lined-up grid shrinks line by line and stays one.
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
  default; the app names the panes that are peers), the stage's empty mark (`Stage`'s `emptyMark`, none by default),
  what a pane holds, what a message is about (status scopes), and whether one button maximizes a pane and expands the
  shell (both, called by the app).
- **Toolbars are the app's to place** (not decided here): each stage keeps its own slots (a toolbar per pane, shown from
  its port's status: `Stage`'s `toolbarShown`; its bottom bar clear of the shared chrome: `Stage`'s `insets`), and
  `ShellView`'s `over` has a status and a corner once over the whole main area (a shared toolbar follows the shell's
  `activePane`). The shell's own marks: a hairline between panes, and, where the app asks (`paneMark`), an accent line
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

### 2.2 The core and its parts

A shell is a core and the parts it is given (`ShellOptions.parts`): `new ShellModel({ parts: [windows(), rail()] })`, or
`standardParts()` for all of them. The core is the layout value and its operations, the docked tree, the main area with
its region, folds, holds, who changed what, the store and the undo. The parts: `windows` (§2, Window geometry), `bands`
and `placements` (§2.1), `layers` (§3.6), `rail` (§3.2), `compact` (§3.7), `dragging` (§3.10). None is given by default.
Why: an app with two docked panels should not load, nor have in its menus, windows and cards; and what a part needs of
the shell is said once, for the shell's own and an app's alike.

- **A part is a value** (`ShellPart`: `id`, `model(host)`). Its model (`PartModel`) has what the shell asks of every
  part, each optional: `fit`, the layout as it leaves it at every write (a window inside the main area, a cap per edge);
  `saved`, the layout as it is kept; `insets`, what it takes of the content's edges (several parts' added up); `homes`,
  the view homes that are its own, placed in the layout or opened outside it; for views it draws outside the layout,
  `draws` with `drawn`, `close` and `shown`; `api`, its own operations. No member is for one part. Why: a hook only
  windows need is windows' code in the core under another name.
- **What a part is given** (`PartHost`): the shell, its options, `edit` (an operation as an act of who does it), the
  rectangle no docked part covers. It is made with the shell: it reads and follows states then, and writes later.
- **What it draws** (`view`, `PartView`): the shell has named places and each part fills those it needs, in the parts'
  order: `content` (over the panes, under the app's chrome), `main` (over it), `cover` (over that and the folded bottom
  group's button: a maximized pane, a page) and `corner` (its top corner, after Put back) in the main area, in this
  order in the DOM (Tab's and F6's); `dock` (over the docked tree's columns) and `beside` (at the tree's end edge) in
  the desktop layout; `compact`, in place of the desktop layout in that mode; `over`, over the whole shell. A place is a
  function of what a part draws with (`PartViewHost`: the shell, its elements, the views' bodies, `ShellView`'s props),
  called once each time the place is made, in its scope. `escape` is what Escape ends of it (§4). `ShellView` names no
  part. Why: a part not given is then not loaded, its sheet with it, and an app's own is drawn as the shell's are.
- **A part shows a view** by `KeptFrame` with the host's `bodies` (§3.1): its body is kept while the part draws it
  (`draws`), as it moves to a window or the dock and back.
- **One an id**: a later part of an id takes the place of the one before, so an app replaces one of the shell's.
- **Asking**: `hasPart(id)`; `part(id)`, its `api`, or none. `shell.bands` and `shell.placements` are for code whose
  shell has them: without the part they throw, naming it. The layers' states (`card`, `page`, `modal`) are empty
  instead.
- **What a missing part would do is refused** as a value, `{ refused: 'noPart', part }`, before the lock and the view's
  own rules, whoever asks: a move to a window or a band, `float`, `toggleRail`, `place`, `grid`. Its words (`noPart`:
  "This app has no windows") are said only to a person who asked by name; a menu leaves the row out, a drag has no such
  zone, and no command is made. A hold's own change that makes a window or a band has it taken out.
- **A home that is a missing part's** (`float`, `card`, `band` …): the view still waits to be shown, then opens in the
  right group.
- **Without `rail`** the right column always shows, and folds to an edge as the left does (`FoldedEdge`, §3.3), its head
  rested alone to its header; no width is kept for a rail. Without a part that draws `compact` (whatever its id) the
  mode is `desktop` at every width.
- **A stored layout that has a missing part's** (windows, bands, the rail hidden) loses nothing (`LayoutAside`): that is
  kept aside as it was and is in what is saved. A view that was there counts as closed: hidden at its docked home, so it
  is where hidden views are listed, or not placed when its home waits for `show`. Opened, it goes to its home among what
  there is, and its stored place is no more; closed again, it is back there. Why: one app's layout opened in a smaller
  one and back must not cost the person's windows, and a view they had must be findable.
