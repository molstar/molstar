# Plan: slice-4

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-4`. Components: the agreed [components](../../design/components.md) design (C1–C14), each a pattern
fixed once in `@molstar/ui` and taken by every view. Some are partly built: cut text's tooltip rule and the row tip
(`data-tip-overflow`, `data-tip-row`) exist and some callers take them (C1); some params fields are named (C6);
`Segmented`'s fit reads its names (C8); the shell keeps its own frames alive (`KeptFrame`, C10); `Breadcrumb` landed
in slice-3 (C12). The rest are new: a legend that acts and its `_spec` (C2), timeline rows (C3), a grouped list and its
`_spec` (C4), a tree row's focus within a frame (C5), `Button`'s `data-*` (C7), the jsdom warning (C9), a cascading eye
(C11), `Meter`, a toolbar's caption and badge, `StepCard`'s `textSize` (C12), a changed view's mark (C13), and the
specs' examples in generic words (C14). slice-3's carried items for the package land here. At the close, every view
takes one cut-text rule, a legend can show, hide, select and open a menu on what it lists, a list can group and open
rows in place, and every form control has a name.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (closed 2026-12-05) |
| `slice-1` | the layout | the split, edge containers, chosen views and locks, folds, the drag, Move to, undo, resets (closed 2026-12-06) |
| `slice-2` | the main area and the stage | `over` and the free rectangle, placements, bands, the toolbar line, chrome slots, the keeper (closed 2026-12-06) |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar, the selection bar, find, the pick path, contexts, the ladder (closed 2026-12-06) |
| `slice-4` | components | C1–C14 |

## The designs

| Design | Lanes |
|---|---|
| [components](../../design/components.md) (C1–C14) | ROWS, LEGEND, LIST, TREE, PLAYBACK, FORMS, DOM, WORDS |
| slice-3's carried items (`../slice-3/fixes.md`, Carried) | WORDS, CARRIED |

## How this work runs

- The method's loop with slice-1's, slice-2's and slice-3's fold-backs in it (`_method/`): every behaviour lane
  reviewed by a second agent, its unverified items sent back as "check and fix if real"; the parts played inside
  Struct\*'s viewer before each gate; a moved perf or size row named in the lane's report; a follow-up from the
  scaffold, never a merge into a running lane.
- A removal says where the focus goes (dom § 7): a part that removes the focused element (a legend entry's menu
  closing on a change, a grouped list's open row, a kept part hidden) names the place, and its test reads
  `activeElement` (slice-3's B1).
- Each design API names its adopter or "none this slice" (Gate 0 question 3, slice-3's B2).
- A change to a shared part lists every app that composes it, and an app's tests drive the real parts (slice-3's B3):
  C1, C6 and C8 change what Struct\*'s and Seq\*'s views draw with no app change.
- A look correction takes the narrowest token; the class test holds every new class.
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.
- The specs move with the code: each lane writes the sections the design's `## In the specs` names (styles › 10 and
  › 5, legend › 1 and list › 1 (new `_spec`s), playback › 3, tree › 1 and › 2, params › 2, dom › 1, shell › 3.2).
- Invariant from the app layer: no Struct\* or Seq\* word, kind or default in `packages/ui`.

## Done when

- C1: every row, the toolbar's words, a selection bar's words and a legend's entries show their whole text on hover
  only while cut (`ViewRow`, `TreeRowView`, `Toolbar`, `SelectionBar`, `Legend`), never over a title of their own.
- C2: `Legend` with `id`s, `shown`/`toggle`, `selected`/`select`, `menu`, `header`, the `outline` and `hatched`
  glyphs, its width bounds and scroll; a plain key unchanged; the legend `_spec`.
- C3: `TimelineRow` and `PlaybackBar`: a lane's name whole on hover, the rate list never clipped, `format(position)`,
  the empty state with no clock, within their box (a test reading the boxes).
- C4: `GroupedList` in `components/list/`: heads with counts that fold, rows that open in place (`openMany`), the
  selection grammar, virtualized with sticky heads, the tree's keys; the list `_spec`; its scroll 0 B warm.
- C5: a tree row's focus in one frame write; its budget measured in `test:browser`.
- C6: every params control named by its row's label; a test asks every control of a form for its name.
- C7: `Button`, `OverlayButton` and `ActionToolbar` items pass `data-*`, reactive ones followed.
- C8: `Segmented`'s label above it in a narrow container, a `Select` below its segments' width.
- C9: the jsdom warning reproduced in a consumer's run and fixed at its cause, or closed as not reproduced.
- C10: `Kept` in `dom/`, the shell's frames on it.
- C11: `cascadeShown` in `components/tree/`.
- C12: `Meter`; a toolbar's caption and badge as one item; `StepCard`'s `textSize`.
- C13: `ShellModel.markChanged(ref)`, a dot on the view's rail button and tab until it shows.
- C14: the specs' examples in generic words, their rules unchanged; the app words left in the status line's tests,
  stories and spec gone.
- slice-3's carried items for the package: the command menu's announcement test on fake timers; the allocation
  guard's exit (Gate 0 question 7).
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

1. **The lanes and their order** as below (ROWS, LEGEND and LIST together; GATE 1 on the two new APIs; TREE,
   PLAYBACK and FORMS together; DOM and CARRIED together; WORDS last, after every spec it edits is merged).
   **Recommended**: yes.
2. **What is built stays and is finished**: C1's tooltip rule and row tip, C6's named fields, C8's fit and the shell's
   `KeptFrame` are extended, not replaced; `Breadcrumb` (C12) is out (built in slice-3). Each lane's first commit is a
   test of what stands, passing on the parent. **Recommended**: yes.
3. **Adopters** (slice-3's B2): C1, C6, C7 and C8 change every app's views with no app change (their tests in
   Struct\* and Seq\* at each merge, the look played in the viewer); C10's adopter is the shell's frames; C2's legend,
   C4's grouped list, C11's cascade and C13's mark: **none this slice**, each a story and a test in the package, their
   adoption in Struct\*'s TODO for its authors. **Recommended**: yes; an adopter the authors name becomes a STRUCT lane
   after stage 2, its before-tests first.
4. **C14 rewrites the authors' examples** (the design's Tension): the specs' examples become generic, every rule kept
   word for word; a rule that cannot be said without the app word is asked, not rewritten. **Recommended**: yes.
5. **C9 reproduced first**: run in Struct\*'s jsdom tests; if no run shows the warning, the item is closed as not
   reproduced and nothing is filtered. **Recommended**: yes.
6. **C5's budget** in `test:browser` (an opt-in tier, by hand at the gate, never in CI), a row's focus to its frame at
   most a plain button's plus 4 ms. **Recommended**: yes.
7. **The allocation guard's exit on a moved row** (carried twice): cut; the lanes name every moved row in their report
   (held in slice-2 and slice-3), and the guard keeps failing past its tolerance. **Recommended**: cut.
8. **The size budget** (slice-3's B5, a budget names what it counts): the shell view's first load grows at most 2 kB
   (`Kept`, the changed mark); the stage view at most 3 kB (the legend's acting parts, cut text); `headless models`
   and `commands alone` not grown (no component enters them; 2.9 and 3.1 kB of room left). **Recommended**: yes.
9. **Lanes at once**: three where they do not overlap, never two in one file. **Recommended**: yes.

## Testing strategy

- Every behaviour a story and a jsdom test driving its gesture (pointer, keys); the stories the contract
  (`Components/Legend/Acting`, `Components/List/Grouped`, `Components/Segmented/Narrow`, …).
- Cut text tested on laid-out boxes (a test that fakes `clientWidth` alone is not enough: slice-3's selection bar).
- A focus moved by a removal read as `activeElement` after a keyboard press.
- `GroupedList`'s scroll 0 B warm (`components/list/_test/grouped-list.quick.ts`); a row's focus in one frame write
  (`components/tree/_test/tree-focus.browser.ts`).
- Struct\*'s and Seq\*'s tests at every merge; their look played in the viewers before each gate.

## Stages and lanes

### Stage 1: the new APIs and the rows

- **ROWS** (`briefs/rows.md`, strong): C1 cut text in `TreeRowView`, `Toolbar`, `SelectionBar` and the legend's entries
  (`ViewRow`'s row tip checked); C7 `data-*` on `Button`, `OverlayButton`, `ActionToolbar`; C12 `Meter`, a toolbar's
  caption and badge, `StepCard`'s `textSize`. Owns `button/`, `toolbar/`, `tooltip/`, a new `meter/`, `caption/`.
- **LEGEND** (`briefs/legend.md`, strong): C2 and the legend `_spec`. Owns `legend/`.
- **LIST** (`briefs/list.md`, strong): C4 `GroupedList`, the list `_spec`, its quick case. Owns a new `list/`.
- **GATE 1** after LEGEND and LIST: their API read against C2 and C4 (a short sheet).

### Stage 2: the tree, playback, forms

- **TREE** (`briefs/tree.md`, strong): C5 a row's focus in one frame write and its browser budget; C11 `cascadeShown`
  in a module of its own (`tree.tsx` is at 820 lines). Owns `tree/`.
- **PLAYBACK** (`briefs/playback.md`, fast): C3. Owns `playback/`.
- **FORMS** (`briefs/forms.md`, fast): C6 every control named, its test; C8 `Segmented` narrow. Owns `params/`,
  `segmented/`.

### Stage 3: the runtime and the carried items

- **DOM** (`briefs/dom.md`, strong): C10 `Kept` in `dom/`, the shell's `KeptFrame` on it; C13 `markChanged`. Owns
  `dom/`, the shell's rail and tabs.
- **CARRIED** (`briefs/carried.md`, fast, beside DOM): C9 reproduced in Struct\*'s jsdom run first; the command
  menu's announcement test on fake timers; question 7's answer. Owns test setup and `command-menu/_test/`.

### Stage 4: the words

- **WORDS** (`briefs/words.md`, fast): C14 every spec's examples generic (the rules unchanged, each rewrite listed);
  the app words in the status line's tests, stories and spec. After every lane that writes a spec is merged.

### Last stage: use, measure, finalize

- **GATE 2** (the look): the built stories and Struct\*'s and Seq\*'s viewers, 1440 and 800, light and dark, pointer,
  keys and touch.
- **FIXES** after GATE 2; **the novice pass**; **the measurements**; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the shell view, loaded first | `pnpm -C packages/ui size` | 266.3 kB after ROWS (265.7 at the slice's start); at most +4.2 kB (`Kept`, the changed mark, the novice pass's name and focus fixes; raised from +2, then +2.5, by the authors), bound 291 | 3 |
| the stage view | `pnpm -C packages/ui size` | 207.5 kB now; at most +3 kB (the legend's acting parts, cut text), bound 225 | 1 |
| headless models, commands alone | `pnpm -C packages/ui size` | not grown (217.1, 189.9 kB; bounds 220, 193) | each merge |
| a grouped list's scroll frame | `components/list/_test/grouped-list.quick.ts` (`test:perf`) | 0 B warm, counting everything the frame allocates | 1 |
| a tree row's focus to its frame | `components/tree/_test/tree-focus.browser.ts` (`test:browser`) | at most a plain button's + 4 ms, the median of runs | 2 |
| the quick lane | `pnpm test:unit packages/ui` | grown only by the new tests' share; no test over a second | each merge |

## Order and parallelism

ROWS, LEGEND and LIST together (their own components; ROWS touches the legend's entries' cut text only through the
tooltip rule, never `legend/`'s files: LEGEND puts the attribute on its entries). TREE, PLAYBACK and FORMS together.
DOM and CARRIED together. WORDS alone, last.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder.

## Known risks

- `tree.tsx` at 820 lines: C11 in its own module, C5's batching in dom's frame lane.
- C1 and C8 change what every view draws: Struct\*'s and Seq\*'s look tests and stories see it; a diff a design does
  not explain is asked.
- `headless models` has 2.9 kB of room: a component's headless model kept out of that entry.

## Out of scope

Struct\*'s adoption of C2, C4, C11 and C13 (its authors', Gate 0 question 3); Struct\*'s viewer followups in its TODO;
Seq\*'s menus and keys.

## Briefs to write

ROWS, LEGEND and LIST after Gate 0; TREE, PLAYBACK and FORMS after GATE 1; DOM, CARRIED after stage 2's merges; WORDS
after stage 3's; FIXES after GATE 2.

Re-planned 2026-12-06: Gate 0 agreed, its nine questions as recommended (the authors: "Yes, as recommended"); the
allocation guard's exit cut (question 7); C2's, C4's, C11's and C13's adoption filed in Struct\*'s TODO (question 3).

Re-planned 2026-12-06: GATE 1 agreed as recommended (the authors: "Yes, as recommended"); C2 and C4 amended; TREE's
`test:browser` tier gains a cut-text and a sticky-head case (question 6); three items to FIXES (questions 3–5).

Re-planned 2026-12-06: the shell view's budget raised from +2 to +2.5 kB (the authors: "Yes, raise and merge"): DOM's
review fixes (five bugs, then four items) took it to +2.47 kB after a trim; no behaviour dropped for the budget.

Re-planned 2026-12-06: GATE 2 agreed as recommended (the authors: "Yes, as recommended"); FIXES carries the look items
and `fixes.md`'s open ones, one lane (`briefs/fixes.md`, strong); the jsdom flattening and the domain words to the next slice.

Re-planned 2026-12-07: the shell view's budget raised to +4.2 kB (the authors: "Undo trim, raise budget"): FIXES-2-UI's
names and the fold's focus kept synchronous rather than loaded on first use (a trim of 1.5 kB reverted).
