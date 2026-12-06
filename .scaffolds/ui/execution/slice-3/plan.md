# Plan: slice-3

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-3`. Menus, selection, keys: the agreed [menus and selection](../../design/menus-and-selection.md) design
(M1 one context menu by kind, M2 one selection grammar in every list and its drawing, M3 the selection bar, M4 find in
the command menu, M5 a pick along a path and the breadcrumb) and the [keys](../../design/keys.md) design (K1 contexts,
K2 the Escape ladder, K3 the chord rules public). Struct\*'s viewer moves onto them where it keeps its own copy today
(its atom and canvas menus, its picks in lists, its Escape order, its chord copies), each behaviour recorded before the
move. slice-2's carried items land here (a band dragged by its title, Escape before focus, submenus' side, a guide over
a tool button, the dead `msui-list` class in Struct\*). At the close, the keys and selection mocks are deleted (the
built parts play every story they had), and an app can give a thing one menu on every surface, select in every list the
same way, find things in the command menu and scope its keys by a named context.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (closed 2026-12-05) |
| `slice-1` | the layout | the split, the bugs, edge containers, chosen views and locks, folds, the drag, Move to, undo, resets (closed 2026-12-06) |
| `slice-2` | the main area and the stage | `over` and the free rectangle, placements, bands, the toolbar line, chrome slots and corner stacks, the keeper; Struct\* on the shared parts (closed 2026-12-06) |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar and its drawing, the selection bar, find, the pick path, contexts, the ladder |
| `slice-4` | components | C1–C14 |

## The designs

| Design | Lanes |
|---|---|
| [menus and selection](../../design/menus-and-selection.md) (M1–M5) | SELECTION, MENUS, LISTS, BAR, STRUCT |
| [keys](../../design/keys.md) (K1–K3) | KEYS, STRUCT |
| [docking](../../design/docking.md) (a band's title as a drag source) | CARRIED |

## How this work runs

- The method's loop with slice-2's fold-back in it (`_method/`): every behaviour lane reviewed by a second agent before
  its merge, its unverified items sent back as "check and fix if real" (B7); the shared parts played inside Struct\*'s
  viewer before each gate, light and dark (B1); a moved perf or size row named in the lane's report (B5); a follow-up
  from the scaffold, never a merge into a running lane (B6).
- An app moved onto a shared part keeps its behaviour (B2): STRUCT records each before (a menu's rows, Escape's order,
  what Shift and Mod do on its canvas and in its lists) in a test that passes on the parent, then switches.
- A look correction takes the narrowest token (B3); the class test (styles §9) holds every new class.
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.
- The specs move with the code: each lane writes the sections the designs' `## In the specs` name (context-menu › 3,
  selection › 1 and 2 (a new `_spec`), status › 2, commands › 5, 6.2, 6.5, shell › 4).
- Invariant from the app layer: no Struct\* word, kind, level or default in `packages/ui`.

## Done when

- `ListSelection` over a port, `fromPointer` and `fromKey` by the platform's Mod, a text field's keys never taken;
  `PickPath` with `widen`, `narrow` and `auto`; headless, in `selection/` with its `_spec`.
- `ContextMenus` by kind with contributors, nine rows and More…, the title row with widen and narrow and Alt+↑ ↓, the
  selection's menu; `installMenuRoutes` delegated, with the press, the menu key, Shift+F10, the hold, a right-drag
  opening nothing; `RowMore` the same menu; submenus open on the side with room.
- `Tree` takes `selection` (its `selected` gone, its callers moved), `VirtualList` and a multi `OptionList` too;
  members one block in the selected fill, a lit row the hover step, the ring on one row; `hovered` written on change.
- `SelectionBar` in the stage's `row` slot with Narrow to, actions and ⋯; find sources in the command menu with their
  box, captions, Show all and cancelling; `Breadcrumb` cut from the middle.
- Contexts (`manager.contexts`), `yields`, conflicts and shadows by context, Help's one row a key; `escapeLadder` after
  the overlay dismissal, with the shell's `over` rung, and Escape working before anything has the focus;
  `parseChord` and `fieldKeepsChord` exported from `commands/keys`, the keymap's private copy that function.
- Struct\*'s viewer: its atom and canvas menus two kinds' routes; its lists' picks through `ListSelection`; its
  Escape order a ladder of its rungs; its and its plugin's chord copies gone; its selection bar on `SelectionBar`, its
  look unchanged except where a design says; `msui-list` gone from it and the extension; its apps and Seq\* green.
- slice-2's carried items: a band dragged by its title; a guide over the stage's tool button at 800 px.
- The keys and selection mock folders deleted; every story they had played on the built parts in Storybook.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

1. **The lanes and their order** as below (SELECTION and KEYS together; GATE 1; MENUS, LISTS and BAR together; STRUCT
   after them; CARRIED beside STRUCT). **Recommended**: yes.
2. **Struct\*'s moves**, each behaviour as it is now (B2): its atom and canvas menus onto `ContextMenus` (their rows,
   order and words recorded first); its list picks onto `ListSelection` (Shift and Mod on its canvas stay its own
   binding, the design's "ranges on the canvas" rejected); its Escape order onto `escapeLadder` (the rungs in today's
   order); `chordOfId` in the viewer and in its plugin, and the viewer's `fieldKeepsChord`, onto the exported rules
   (both packages depend on `@molstar/ui`). **Recommended**: yes.
3. **Struct\*'s selection bar** onto `SelectionBar`: its words, count and actions as today, Narrow to only where it has
   kinds now. **Recommended**: yes; a look difference asked at GATE 2, never decided by the lane.
4. **`Tree`'s `selected` replaced by `selection`**, no shim (nothing released), its callers moved in LISTS.
   **Recommended**: yes.
5. **Seq\***: its context menu (`openContextMenu`) and its own `parseChord` (its bindings) stay; Seq\* is out of this
   slice's moves. **Recommended**: yes.
6. **`msui-list` in Struct\*** (47 places in its viewer and storybook, one in an extension): defined nowhere and read by
   nothing, so it draws nothing; removed in STRUCT, and Struct\*'s viewer gets its own class test (the package's
   rule, its own stylesheets). **Recommended**: yes.
7. **The size budget** (B2 of slice-1): the shell view and commands alone measured at the first drawing lane's merge
   (MENUS or BAR) and the bound set there, about 10 % over; the menus' routes and find in the commands bundle, not the
   shell view's first load where they are not used. **Recommended**: yes.
8. **Lanes at once**: three where they do not overlap, never two in one file. **Recommended**: yes.

## Testing strategy

- Every behaviour a story and a jsdom test driving its gesture (pointer, keys, the hold with fake timers); a story's
  controls through the real keymap.
- `ListSelection`, `PickPath`, contexts and the ladder headless and pure (events in, calls out); `ContextMenus`'s
  merge and cut DOM-free.
- The mocks' twins are the first tests of the built parts: each twin case under `mocks/keys/_test/` and
  `mocks/selection/_test/` has its built equivalent before its mock is deleted.
- STRUCT's before-tests (B2) pass on the parent and after the switch, unchanged.
- Performance: `extend` over 100k rows one `set` call and no per-row allocation; a hover written only on change
  (`selection/_test/list-selection.quick.ts`); a keydown reads the active contexts once (`commands/_test/contexts.quick.ts`).
- Struct\*'s tests and Seq\*'s at every merge.

## Stages and lanes

### Stage 1: the models

- **SELECTION** (`briefs/selection.md`, strong): M2's `ListSelection`, `fromPointer`, `fromKey`; M5's `PickPath`; the
  `selection/` folder and its `_spec`; the quick perf case.
- **KEYS** (`briefs/keys.md`, strong): K1 contexts in the manager and the keymap, `yields`, conflicts and shadows, Help's
  rows; K2 `escapeLadder` with the shell's `over` rung and Escape before focus (slice-2's carried item); K3
  `parseChord`, `fieldKeepsChord`. Owns `commands/` (not `command-menu/`); beside SELECTION.
- **GATE 1** after both: the models' API read against M2, M5, K1–K3 (a short sheet).

### Stage 2: what is drawn

- **MENUS** (`briefs/menus.md`, strong): M1: `ContextMenus`, `installMenuRoutes`, the title row's steps and Alt+↑ ↓,
  the selection's menu, More…, the hold; `RowMore`; submenus on the side with room (slice-1's carried item). Owns
  `components/context-menu/`.
- **LISTS** (`briefs/lists.md`, strong): M2 drawn: `Tree`'s `selection` and `hovered`, `VirtualList`, a multi
  `OptionList`; the members' fill, the lit row, the ring; `Tree`'s callers in Struct\* moved. Owns `tree/`,
  `virtual-list/`, `select/`.
- **BAR** (`briefs/bar.md`, strong): M3 `SelectionBar`; M4 find sources in the command menu; M5 `Breadcrumb`. Owns
  `status/`, `command-menu/`, `breadcrumb/`.

### Stage 3: the apps

- **STRUCT** (`briefs/struct.md`, strong): the before-tests first (B2); then Struct\*'s menus, picks, Escape order,
  chord copies and selection bar onto the shared parts; `msui-list` removed and its viewer's class test; its own copies
  deleted; its look tests green, a diff explained by a design or asked.
- **CARRIED** (`briefs/carried.md`, fast, beside STRUCT): a band dragged by its title (the drag's sources); a guide over
  the stage's tool button at 800 px. The shell's and the stage's files, not Struct\*'s.

### Last stage: use, measure, finalize

- **GATE 2** (the look): the built stories and Struct\*'s viewer, 1440 and 800, light and dark, pointer, keys and
  touch (B1).
- **FIXES** after GATE 2; **the novice pass**; **the measurements**; **FINALIZE** (the loop's). The mocks deleted by
  the lane that ports their last twin (keys: KEYS; selection: BAR).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the shell view, loaded first | `pnpm -C packages/ui size` | 264 kB now (260.9); re-set at the first drawing lane's merge, +10 % (Gate 0 question 7) | 2 |
| commands alone | `pnpm -C packages/ui size` | 188 kB now (185.0); re-set as above | 2 |
| a selection's extend over 100k rows | `selection/_test/list-selection.quick.ts` (`test:perf`) | one `set` call, 0 B a row | 1 |
| a keydown with contexts | `commands/_test/contexts.quick.ts` (`test:perf`) | 0 B warm | 1 |
| the quick lane | `pnpm test:unit packages/ui` | grown only by the new tests' share; no test over a second | each merge |

## Order and parallelism

SELECTION and KEYS together (`selection/` against `commands/`). MENUS, LISTS and BAR together (their own components;
LISTS moves `Tree`'s callers in Struct\*, the only lane in Struct\*'s files in stage 2). STRUCT after them; CARRIED
beside it (the shell and the stage, not Struct\*'s files).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder.

## Known risks

- `commands/manager.ts` is at about 823 lines and `context-menu.tsx` at 708: contexts and the routes go in modules of
  their own, the manager and the menu one delegation each.
- Struct\*'s look tests see every menu and list change; its picks moving to a shared grammar may move behaviour: the
  before-tests hold it, a difference asked.
- Alt+↑ ↓ while a menu is open against the menu's own arrows (menus, Tensions): taken in the capture phase only when
  the menu has a path.

## Out of scope

Components C1–C14 (slice-4); Seq\*'s menus and keys; a drag to select in a list (rejected); ranges on a canvas
(rejected); Struct\*'s canvas marking of members (its own).

## Briefs to write

SELECTION and KEYS after Gate 0; MENUS, LISTS and BAR after GATE 1; STRUCT and CARRIED after stage 2's merges; FIXES
after GATE 2.

Re-planned 2026-12-06: Gate 0 agreed, its eight questions as recommended (the authors: "Yes, as recommended").

Re-planned 2026-12-06: GATE 1 agreed as recommended (the authors: "Yes, as recommended"); `headless models` re-set at 220 kB and `commands alone` at 193 kB (217.1 and 189.8 measured after KEYS: K1–K3's API in the public entry), every later brief running `size`.

Re-planned 2026-12-06: the shell view's bound re-set at MENUS' merge, the first drawing lane (Gate 0 question 7): 264.5 kB measured, 291 kB; `commands alone` unchanged by the drawing lanes, kept at 193 kB.

Re-planned 2026-12-06 (FINALIZE): a selection's extend budget reads "one `set` call; nothing a row but the ids array the
port receives (8 B a row)": the array is the call's argument (800 044 B over 100k rows, its own work 44 B); "0 B a
row" could not count it.
