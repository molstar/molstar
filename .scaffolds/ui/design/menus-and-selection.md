# Menus and selection: one menu by the kind of the thing, one grammar for selecting in every list

## Intent

A person right-clicks a thing (on the canvas, on a row, on a legend's entry, on a node of a chart) and gets the same
menu, because the menu belongs to the thing, not to the surface it was drawn on. In every list they select many the
same way, and the selection bar says how many and of what. The command menu finds things, not only commands. An app
declares the kinds, the rows, the levels and the words; `@molstar/ui` gives the routes, the grammar and the parts.

## Precedents

- Figma, Finder, VS Code's explorer: taken, click, Shift+click for a range from an anchor, Cmd/Ctrl+click to toggle,
  Cmd/Ctrl+A, Escape to clear, the same in every list; the selection's count in a bar; not taken, a drag to select in
  a list (a drag reorders, components' reorder).
- macOS's and Linear's context menus: taken, a title row naming the thing, rows greyed with their reason, a menu of the
  selection when the pressed thing is in it, menus open on the press; not taken, menus over a dozen rows.
- Raycast, Linear's ⌘K: taken, a find mode with the query in its own box and answers grouped by source; not taken, a
  mixed list of commands and things without captions.
- Blender's and Figma's selection depth (Alt+click, Enter / Shift+Enter to go into and out of a group): taken, a pick
  along a path that widens and narrows without a second click; not taken, depth by repeated clicks.

## Decision

### M1. One context menu by kind

- **`ContextMenus`** (`components/context-menu/routes.ts`, DOM-free model plus its view): the app declares
  `kindOf(target): string`, and routes per kind, each `{ rows(target): readonly MenuRow[]; more?(target) }`; a row is
  a command row (`commandItem`, commands › 7: its title, icon, key and `when` reason) or a choice (a submenu). Several
  contributors add rows to a kind by name (`after?: rowId`), merged in registration order. The menu shows at most
  `MenuMostRows` (9) rows, the rest under a separated **More…**. Why: a menu is read at a glance; past nine it is
  searched, and the command menu is for that.
- **The title row** (`title(target)`, the app's words) and, when the app gives a path (`steps?(target)`, M5), widen
  and narrow buttons in it, each named with the level it goes to and its key; while open, Alt+↑ and Alt+↓ re-open the
  menu one step up or down at the same point.
- **The selection's menu**: when the target is in the selection the app reports (`inSelection(target)`), the menu is
  the selection's (`kindOf` of the selection, `ContextMenus.selectionKind`), so an action on a row acts on the set.
- **Routes** (`installMenuRoutes(el, menus, find(eventTarget) → { target, anchor } | undefined, { hold })`, delegated
  on a container: one listener a list, not one a row): `contextmenu` at the pointer; the menu key and Shift+F10 under
  the anchor; a held press (`holdMs` 500, still within `DragSlopPx`) on touch and, with `hold`, on a mouse, its ending
  click swallowed so it picks nothing; a right-drag that moved past the slop opens nothing (it panned). A row's ⋯
  (`RowMore`) opens the same menu under itself.
- **What a row may do to the UI** (styles › 10's rule, here stated once): reveal a part it needs (`shell.reveal`), never
  move the toolbar, the rail, the selection bar or the main area's size.

### M2. One selection grammar in every list

- **`ListSelection<K>`** (`selection/list-selection.ts`, DOM-free): bound to a selection the app owns through a port
  (`{ value: ReadonlyState<ReadonlySet<K>>; set(keys: readonly K[]): void; clear(): void }`), over the rows as shown
  (`rows: () => readonly K[]`, the filter's hits); its own state is only the anchor. `click(key)` sets the anchor and
  selects it alone (or the app's `selectOne`); `toggle(key)` (Mod) sets the anchor and toggles; `extend(key)` (Shift)
  selects the shown rows from the anchor to it, the anchor kept; `all()` (Mod+A) the shown rows; `escape()` clears
  and returns false when already empty, so Escape goes on to the next rung (keys K2), and forgets the anchor. Shift
  with Mod replaces the selection with the range (Finder's adding of the range not taken); a Shift on a row not shown
  changes nothing. Why a port: the selection is the app's (a canvas, a sequence and a list share it); the list only
  says what the person did.
- **`fromPointer(e)` and `fromKey(e)`** map an event to the call by the platform's Mod (`KeyPlatform.mac`); a Mac's
  ⌃-press (with any other modifier) is the context menu's; a non-primary button, an IME's key and a key another handler
  took are never taken, nor a repeat of Mod+A or Escape (a held Shift+↑↓ steps a row a repeat); a text
  field's keys are never taken.
- **`Tree` and the lists take it**: `Tree`'s `selected` (one key) is replaced by `selection?: ListSelection<string>`
  (`aria-multiselectable`, `aria-selected` per row, each member lit); one key is a selection of one, its callers in
  Struct\* moved in the same change. `VirtualList`, the grouped list (components C4) and `OptionList` where it is multi take it
  too.
- **How a selection is drawn** (styles › 8.5's picked row, for many): every member row takes the selected fill
  (`aria-selected`) and nothing else: no box, no accent edge, no border of its own; members next to each other read as
  one block because their fills meet (no gap, no inner line). A row lit from elsewhere (a hover on the canvas, a member
  of a selected parent the app reports, `lit?`) takes the hover step's fill, never an edge. The keyboard's focus is the
  focus ring on one row only (inset, `:focus-visible`); the anchor has no mark. Tab into a list rings the last
  selected row, else the first; after a pointer press the ring hides and the cursor stays on the pressed row (the
  arrows move from it); find's active row (the combobox's active option) is lit (the hover step), not picked; a
  context menu opened by the pointer rings no row, from the keyboard its first. Why: per-row boxes doubled their edges
  where members met and fought the parent's edge (gate 0b, the authors: "the UI for the selection isn't really very
  nice .. e.g. with how the "borders compose"").
- **A hovered row the app sets** (`hovered?: State<K | undefined>`): written by the list on pointer over (delegated),
  read back to light the row a hover elsewhere names (the canvas's), written only when it changes.

### M3. The selection bar

`SelectionBar` (`status/selection-bar.tsx`), for the stage's `row` slot: the selection in the app's words with its
count (`count: ReadonlyState<number>`, `label: ReadonlyState<string>`), a press on it runs the app's `focus`, its ✕
`clear`; for a set of several kinds, a **Narrow to** button per kind with its count (`kinds?: ReadonlyState<{ id;
label; count }[]>`, `narrow(id)`); then the app's first actions (`actions?`, command rows with reasons) and ⋯ for the
selection's menu (M1). One line; short of room, its actions drop their words first (icon only, the label kept as
the accessible name and tip), then its words cut (shell D6): the words carry the count. `StatusChip` stays for one
item.

### M4. Find in the command menu

A **find source** (`FindSource { id; title; prefix?; search(query, signal): Promise<FindGroup> | FindGroup }`,
registered with the command menu, commands › 5): a find mode opened by its prefix or a command shows the query in a box
of its own above the list (the query, its parse error or hint under it, the app's), and the answers under captions,
one per source or per group a source returns, each with its count and a **Show all** row past `FindMostRows` (8). A
row picks (`pick(answer)`, the app's: select it, fly to it) or opens its menu (M1). Searching is the app's; the menu
debounces it on the frame (commands › 5.1's filter), cancels the one before through `signal`, and says "Searching…" in
the polite status. Why: a thing is found by its name or a query, and the answers of several sources read best grouped.

### M5. A pick along a path, and a breadcrumb

- **`PickPath<L>`** (`selection/pick-path.ts`, DOM-free): a pick is a path from the root (`steps: readonly { level: L;
  id; label }[]`) and the step it lands on (`at`); the app gives the levels in order and, optionally, a level by a
  measure (`auto(metric) → L`, its thresholds the app's). `widen()` and `narrow()` move `at` along the path with no
  second click; with no pick, they set the level the next click lands on. An unknown starting level is refused, an
  `auto` result outside the levels ignored (the level kept); an integer `at` is clamped into the path, a non-integer
  refused. The model never owns the selection: the app writes it from `at` through its own command.
- **`Breadcrumb`** (`components/breadcrumb/`): a `nav` of the path's steps, each a button (the app's `go(step)`), the
  last the current page (`aria-current`), cut from the middle with an ellipsis menu when it does not fit, the full
  label on hover.

## Defaults

- Context menu: the title row in the label style (styles › 2) with the widen and narrow buttons at its end only when
  there is a path; nine rows; More… a submenu with a hairline above it.
- Selection: members in the selected fill (`--msui-control-active`, as one picked row), contiguous members one block;
  a lit row the hover step; the focus ring on the focused row only; Shift+click with no anchor acts as a click. On a
  canvas, how a member is marked is the app's.
- Selection bar: hidden with nothing selected; "3 items" by default (`labels.count(n)`, plurals through
  `Intl.PluralRules`), the app's words replacing it ("2 files" for one kind, "3 selected: 2 files, 1 folder" mixed).
- Find: the box at the menu's top, its captions as the command menu's, eight rows a group.
- Breadcrumb: one line, 24 px buttons, a chevron between steps.

**Mock**: `Design/Mocks/Selection` (a tree and a list sharing one selection with a stand-in canvas: click, Shift,
Mod, Mod+A, Escape; the selection bar; hover from the canvas), `Design/Mocks/ContextMenu` (the same menu on a row, a
legend entry and the canvas; nine rows and More…; widen and narrow; the selection's menu; hold on touch),
`Design/Mocks/Find` (two sources, a query box, grouped answers). **Precedent**: Finder's lists; Raycast's find.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `MenuMostRows` | 9 | a menu read at a glance | any count |
| `holdMs` | 500 | a press, not a click | ms |
| `hold` on a mouse | off | right-click is there | on |
| `FindMostRows` | 8 | a group read at a glance | any count |
| `SelectionBar` count words | "N items" | generic | the app's |

## Rejected alternatives

- **A selection model inside each list**: two lists and a canvas would each hold a copy and drift.
- **A menu built by its surface** (as now: each owner opens its own): the same thing gets two menus on two surfaces.
- **Ranges on the canvas**: a canvas has no order; the grammar there is Shift adds, Mod toggles (the app's binding).

## Consequences

- **Amends** context-menu (› 4 routes and kinds, › 5 the title row's steps), tree › 1 (selection, hover), commands › 5
  (find sources), status (the selection bar), styles › 10 (the list's keys: Mod+A, Escape).
- **Parts added**: `ContextMenus`, `installMenuRoutes`, `ListSelection`, `PickPath`, `SelectionBar`, `Breadcrumb`,
  find sources; a new `selection/` folder with its `_spec`.
- **Struct\*'s viewer**: its atom and canvas menus become routes of two kinds; its rows' Shift and Mod picks go through
  `ListSelection`; its lists light set members. Seq\*'s context menu keeps `openContextMenu` (unchanged).
- **Edge cases**: a row removed while selected leaves the selection (the app's port decides); an anchor filtered out
  makes the next Shift act as a click; a menu closing after another opened does not clear the other (a token).
- **Performance**: `extend` over 100k rows is one `set` call, no per-row state; a hover written only on change
  (`_test/list-selection.quick.ts`).
- **Matrix cells**: a row × select, extend, toggle, all, clear, menu (pointer, key, hold); a path × widen, narrow.

## Tensions

- **Menu keys while open** (Alt+↑ ↓) against a menu's own arrows: taken before the menu's in the capture phase, only
  when the menu has a path.

## Self-check

- Claim: the menu is the thing's and the grammar is one; both carry no app word.
- Negated: a surface needs its own rows — a contributor adds rows to a kind, not to a surface.
- Inverse cases: clear for select, narrow for widen, Fewer for More; built.

## In the specs

| Decision | Where |
|---|---|
| M1 one context menu by kind | context-menu › 3. Menus open on the press |
| M2 the selection grammar | selection › 1. The grammar |
| M3 the selection bar | status › 2. The views |
| M4 find sources | commands › 5. The command menu |
| M5 a pick along a path, the breadcrumb | selection › 2. A pick along a path |
