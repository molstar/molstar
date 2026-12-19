# Selection: the specification

`packages/ui/core/src/selection/`: how a person selects in a list, and a pick that widens and narrows along a path. Both
DOM-free models; nothing here draws (a list draws its members, an app its canvas); a range's count goes to the announcer
(dom §7), which says nothing without a document. Code comments cite its sections (`selection §1`).

| File                | What                                                                                             |
| ------------------- | ------------------------------------------------------------------------------------------------ |
| `list-selection.ts` | `ListSelection`, `SelectionPort`, `ListSelectionOptions`, `PointerLike`, `DefaultRangeSaid` (§1) |
| `pick-path.ts`      | `PickPath`, `PickStep`, `PickPathOptions`, `PickPathValue` (§2)                                  |

## 1. The grammar

- **The selection is the app's, behind a port** (`SelectionPort<K>`: `value`, a `ReadonlyState<ReadonlySet<K>>`;
  `set(keys)`; `clear()`). A `ListSelection<K>` per list says what the person did and holds no copy: its only state is
  the anchor. Why: a canvas, a band and two lists share one selection; a model inside each list held a copy, and the
  copies drifted.
- **Over the rows as shown** (`rows: () => readonly K[]`, in order, a filter's hits): Shift ranges over them and Mod+A
  takes them; a hidden row is never selected by a range. **A disabled row** (`disabled(key)`, a list's `aria-disabled`
  row) is never taken by a range or Mod+A, which pass over it (Shift+End, Shift+↓ and a Shift press over it), nor by a
  Shift press on it with no anchor. Why: what the person sees is what a range means, and a row that cannot be picked by
  a press cannot be by a range either.
- **The calls**: `click(key)` selects it alone (the app's `selectOne` when given: it picks a parent, it flies there) and
  sets the anchor; `toggle(key)` (Mod) adds or removes it and sets the anchor, keeping members another writer added;
  `extend(key)` (Shift) selects the shown rows from the anchor to it in the rows' order, the anchor kept, so a second
  Shift ranges from the same row; with no anchor, or one the filter hides, it is a click. `extendFrom(from, to)` is a
  Shift+↑↓ (Shift+Home, Shift+End) move from the row `from` to the row `to`: `extend(to)`, the anchor first set to
  `from` when none is shown (the range starts where the focus was). **The anchor is forgotten when the selection changes
  from outside the list** (the port's value is not the one the list's own last call left: a canvas's pick, another
  list's, the app's): a Shift press is then a click and a Shift+↑↓ ranges from the row the focus was on; the list's own
  calls keep it (Mod+A; a Mod press that drops the anchor's row leaves the anchor where it was pressed). A port's `set`
  may land later (an app's commands run async; its `selectOne` too): the anchor holds while the port's value is the one
  before the list's call, or holds the keys it asked for (a new set equal to them, an echo, too: by identity first, then
  size and every key); any other value is an outside change. Read lazily, nothing held on a change. Why: a range from a
  row picked before the canvas replaced the selection took rows the person never chose. A `key` not shown changes
  nothing (no selection, no anchor on a hidden row): a range needs both ends in view. `all()` (Mod+A) a copy of the
  shown rows. `escape()` clears the selection and forgets the anchor, and returns false when already empty, so Escape
  goes on to the next rung of the app's ladder. Why: Finder's, Figma's and VS Code's lists, one grammar everywhere.
- **Events to calls** (`fromPointer(e, key, mac?)`, `fromKey(e, mac?)`, true when taken; `mac` defaults to
  `KeyPlatform.mac`): Mod is ⌘ on a Mac, Ctrl elsewhere. A press: Shift extends (over Mod: Shift+Mod replaces the
  selection with the range, as a plain Shift does; Finder's and Explorer's adding the range to it is not taken), Mod
  toggles, else a click; a button other than the primary is not taken, nor any press with ⌃ on a Mac, whatever else is
  held (macOS opens its context menu on it). A Shift+↑↓ is the list's (it knows the next row): it moves the focus and
  calls `extendFrom`, each repeat of a held key a step (a repeat is not taken by `fromKey`'s Mod+A and Escape only); an
  arrow another handler took (`defaultPrevented`: a row's own control) moves nothing and ranges nothing. Shift+Home and
  Shift+End are the same to the first and last row shown (`extendFrom`: from the anchor, else from the focused row), the
  row moved to brought into view (a long virtual list's last row rendered and focused); with the focus already at that
  end they still range from the anchor, the focus where it is. Why: Finder's, Explorer's and VS Code's lists range to an
  end; a list of thousands is otherwise Shift+↓ held. A key: Mod+A (by `code` on another layout, never with Shift or
  Alt) and Escape (no modifier). A text field's keys (a text input, a textarea, a select, contenteditable; the composed
  path's first item across a shadow root), an IME's (composing, `Process`), a repeat and a key another handler took
  (`defaultPrevented`) are never taken, as the command manager's keys (commands §6.1). Why: the field owns its
  select-all and its Escape; a held key acts once, and a held Escape does not run the next rung. The text-field rule is
  the keymap's (commands §6.1), repeated until `commands/keys` exports it.
- **A range's count is said**: a Shift+Home or Shift+End (`extendFrom(from, to, true)`: the list tells an end from a
  step) and Mod+A (`fromKey`) say how many rows the range asked the port for (its `set`: the app's port may land
  another, a member of its own kept), once a gesture, through the announcer (dom §7), from the focused element (a key's
  gesture: the list has the focus, so a list in a modal is heard in it): `said(count)`, the list's words
  (`ListSelectionOptions.said`; a list that builds its own `ListSelection`, `GroupedList` and `OptionList`, takes them
  as its `said` prop), else `DefaultRangeSaid` ("998 selected"). A Shift+↑↓ and a press say nothing (a row a step: the
  rows drawn say it), nor a Shift+End that is a click (no anchor, no row to range from), nor a range that took none
  (Mod+A on an empty list or one of disabled rows), nor `all()` called by the app (its own command says its result).
  Why: a range to an end selects up to thousands of rows and a screen reader hears only the focused one.
- **A Shift press selects no text**: a list taking the grammar (a tree's rows, a virtual list's) prevents the default of
  a primary Shift+mousedown on a row itself or its words (a control in a row, a field or a button, keeps its own press:
  its caret, its focus), so the browser does not extend the page's text selection over the labels; the row's click
  focuses it. Why: Shift+click ranged the rows and highlighted their words too.
- **A press moves the focus to the row pressed**, with Shift or Mod too (a press on a control in the row keeps the
  control's): the list focuses it on the click it takes, never leaving it to the browser's mousedown (not done on a
  Shift press, above). The cursor is where the person pressed, so Shift+↑↓ after a Shift press grows the range from that
  row. Why: a listbox left the focus on the anchor, and Shift+↓ shrank the range just made.
- **Performance**: `extend` is one `set` with the slice of the rows it passes and nothing a row besides (no set built,
  no per-row state): 100k rows allocate their array only (`_test/list-selection.quick.ts`). Why: a list of every item in
  a large document is that long, and Shift is pressed on it.
- **The grammar's test is one table** (`_test/grammar-table.ts`): each rule above a row (a press alone, with Mod, with
  Shift, with both; the focus after a press, Shift and Mod too; ↑↓, Shift+↑↓ from the anchor and from the focused row,
  held; Home and End; Shift+Home and Shift+End from the anchor and from the focused row, and with the focus already at
  that end; a disabled row never taken, by a range by keys or a press, Mod+A or a Shift press with no anchor; a range to
  an end and Mod+A said, read from the announcer, once a gesture, and Shift+↑↓ and a press not; Mod+A; Escape's clear
  and its return; a Mac's ⌃-press; another button; a repeat and an IME's key; a text field's keys), run by real events
  against every list that takes the grammar (`_test/grammar.test.tsx`: `Tree`, `VirtualList`, `OptionList` of many and
  of one, `GroupedList`, a tree of one pick; each list's own `said` words besides). A list opts out of a row only by
  naming it and why in that file; the opt-outs: a list of one pick (`selectionOfOne`, an `OptionList` without
  `selection`) has no toggle, no range (Shift press, Shift with Mod, Shift+↑↓, Shift+Home and Shift+End: a move; nothing
  counted) and takes no Mod+A; a tree of one pick takes no Escape (the host's); an `OptionList` is a layer, its Escape
  the dismissal (it closes, the selection kept); an `OptionList` of one picks on any click (a ⌃-press and another button
  send none). A new list that takes the grammar joins the table. Why: each list's own tests covered what its author
  remembered, and three lists shipped without Shift+↑↓.
- **Not here**: how members are drawn (the lists', styles, from `value`: the port's, read through the list's
  `ListSelection`), a hover the app sets (the lists'), ranges on a canvas (a canvas has no order: Shift adds, Mod
  toggles, the app's binding).

## 2. A pick along a path

- **A pick is a path from the root** (`steps: readonly PickStep<L>[]`, each `{ level, id, label }`) **and the step it is
  at** (`at`, -1 with no pick); the app gives the levels in order, the widest first (`levels`), the level picks land on
  at first (`level`, the finest by default) and, optionally, a level by its measure (`auto(metric) → L`, its thresholds
  the app's). A starting level not in `levels` is refused (an error); an `auto` level not in them is ignored, the
  current level kept. Why: a level outside the order has no wider or narrower one, and moved from it the pick jumped to
  an end. Why the path: what was picked is one thing at several depths (an item, its group, its folder); the depth is a
  choice made after the click.
- **`widen()` and `narrow()`** move `at` one step along the path with no second click and return false at its ends;
  `wider()` and `narrower()` name the level each goes to (a button's name), none at an end. With no pick they move the
  level the next pick lands on, within the levels. Why: Blender's and Figma's selection depth; depth by repeated clicks
  was slow and could not go back up.
- **`pick(steps, { at?, metric? })`** lands on `at` if given, else on `auto(metric)`'s level for a measure, else on the
  current level; a path not that deep lands on its deepest step above it. An explicit `at` is an integer, clamped into
  the path (past the end, the last step; below zero, the root); a non-integer (`NaN`, 1.5) is refused with an error and
  the pick is unchanged. Why: a step index off by one from a shorter path is ordinary, a `NaN` is a bug to surface. The
  level becomes the step's, so the next pick lands at the depth the person left. `clear()` drops the pick and keeps the
  level.
- **Drawn as a breadcrumb** (`components/breadcrumb`, its own spec): the steps up to `at`, a step's button picking at
  that depth; the path model draws nothing.
- **It never writes a selection**: it holds none; `value` (a `ReadonlyState`, told on a pick, a clear, a move taken) is
  read by the app, which writes its selection from `step` through its own command. Why: one owner of the selection (§1).

## Configuration

| Item                    | Default               | Why                                | Alternatives      |
| ----------------------- | --------------------- | ---------------------------------- | ----------------- |
| `selectOne`             | `set([key])`          | a click selects what was pressed   | the app's         |
| `disabled`              | none                  | every row can be selected          | the app's         |
| `said`                  | `DefaultRangeSaid`    | generic words for any app          | the app's words   |
| Shift with no anchor    | a click               | nothing to range from              | none              |
| `KeyPlatform.mac` (Mod) | detected (⌘ on a Mac) | the platform's own key             | a forced platform |
| `PickPath` `level`      | the finest level      | a click lands on what was under it | any level         |
| `auto`                  | none                  | the level as left                  | the app's measure |
