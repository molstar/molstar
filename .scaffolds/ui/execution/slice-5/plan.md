# Plan: slice-5

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-5`. Checks, words and Struct\*'s adoption: what slice-4 carried. Two kinds of bug that only use found
become checks (slice-4's B1 and B2): a control's name holds its visible words (axe's `label-content-name-mismatch` in
the package's helper), and the selection grammar is one test table run against every list (`Tree` and `VirtualList`
taking Shift+↑↓ through `ListSelection.extendFrom`). The test setup's sheets are flattened for jsdom, so the tests'
computed styles see every rule. The package's domain words (`icon/molecular.ts`, `icon/snfg.ts`'s `SnfgGlyph`, the
stage's molecular placeholders, `forms/labels.ts`'s structure words) get a design, agreed before any moves: the package
is invariant from the app layer. Struct\* takes graphics' modular render passes in its Canvas settings (the effects its
canvas lists, their order, the passes it composes, what the device cannot draw), and the components slice-4 built with
no adopter (the cascading eye, a changed view's mark; the acting legend and the grouped list where its authors name a
use); Molecular Surface's quick Size row hides while only its mesh draws. At the close, no list lacks a key of the
grammar, no control is named without its words by a test's knowledge, `@molstar/ui` carries no app word, and Struct\*'s
canvas settings show what its canvas draws.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (closed 2026-12-05) |
| `slice-1` | the layout | the split, edge containers, chosen views and locks, folds, the drag, Move to, undo, resets (closed 2026-12-06) |
| `slice-2` | the main area and the stage | `over` and the free rectangle, placements, bands, the toolbar line, chrome slots, the keeper (closed 2026-12-06) |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar, the selection bar, find, the pick path, contexts, the ladder (closed 2026-12-06) |
| `slice-4` | components | C1–C14 (closed 2026-12-07) |
| `slice-5` | checks, words, adoption | names and the grammar checked, the domain words' design and moves, Struct\*'s render passes and adoption |

## The designs

| Design | Lanes |
|---|---|
| [components](../../design/components.md) (C2, C4, C11, C13 adopted; C14 widened to the API by the words design) | ADOPT, MOVES |
| [menus and selection](../../design/menus-and-selection.md) (the selection grammar, every list) | GRAMMAR |
| the domain words (a draft, `../../design/domain-words.md`, agreed at GATE 1) | MOVES |
| slice-4's fold-back (B1, B2) and carried items (`../slice-4/fixes.md`, Carried) | NAMES, GRAMMAR, SHEETS, PASSES |

## How this work runs

- The method's loop with slice-1's to slice-4's fold-backs in it (`_method/`): every behaviour lane reviewed by a
  second agent, its unverified items sent back; the parts played inside Struct\*'s viewer before each gate; a
  follow-up from the scaffold; every composition site of a changed shared part listed.
- A name holds its visible words ({#name-holds-words}); one grammar, every list ({#one-list-grammar}); a budget never
  met by deferring the first interaction ({#budget-not-deferral}); a raise names its base (slice-4's B4).
- A real-layout item names its browser case (slice-4's B5): GRAMMAR's Shift+↑↓ in a scrolled `VirtualList`, ADOPT's
  mark on a rail button; the orchestrator runs them at the gates.
- An app keeps its behaviour through a shared part's change: NAMES' renames and MOVES' moves reach Struct\*'s and
  Seq\*'s views; their before-tests first, a look or behaviour difference asked.
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.
- Invariant from the app layer: after MOVES, no Struct\* or Seq\* word, kind or default in `packages/ui`.

## Done when

- NAMES: `testing/axe.ts` runs `label-content-name-mismatch` wherever the helper runs (the shell's, the stage's,
  Struct\*'s accessibility tests); every control it reports fixed or listed as an exception the dom spec names; the
  dom spec's naming rule cites the check.
- GRAMMAR: one table of the selection grammar's keys and pointer rules (`selection/`), run against `Tree`,
  `VirtualList`, `OptionList` and `GroupedList`; `Tree` and `VirtualList` extend with Shift+↑↓ through `extendFrom`; a
  list opting out of a row names it; the selection spec says so.
- SHEETS: the test setup adopts flattened sheets (the shipped CSS unchanged); jsdom's filter by sheet removed; the
  tests that read computed styles see every rule.
- The domain words: a design drafted (each word's home: the app layer, a generic name, or kept with its reason), agreed
  at GATE 1; MOVES carries it out with every caller moved in the same change; the stage's placeholders and the forms'
  labels generic; the tests' and stories' domain fixtures rewritten in the files MOVES touches.
- PASSES: Struct\*'s Canvas settings against graphics' new settings, inventoried first (the effects a canvas lists and
  their order, `postprocessing.priority`; glow light; bloom's reach and knee; tone mapping; the colour space; the
  passes it composes; the device's reasons, as `limitCanvasSettings` gives the classic UI); each missing one built on
  the shared parts or asked; the effect order carried in the look (Struct\*'s TODO).
- ADOPT: Struct\*'s scene tree on `cascadeShown`; its views on `markChanged`; the acting legend and the grouped list
  where Gate 0 names a use; Molecular Surface's quick Size row hidden while only its mesh draws.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

1. **The lanes and their order** as below (NAMES, GRAMMAR and SHEETS together; the words design drafted by the
   orchestrator beside them, GATE 1 on it and on PASSES' inventory; MOVES, PASSES and ADOPT after GATE 1).
   **Recommended**: yes.
2. **NAMES fixes what axe reports**: a control named without its visible words renamed (its words first, the rest
   after); an icon button with no visible words untouched; an exception (a name longer than its words where the words
   alone mislead) listed in the dom spec. **Recommended**: yes.
3. **GRAMMAR's table**: rows for every key and pointer rule of the grammar (click, Mod+click, Shift+click, ↑↓,
   Shift+↑↓, Home/End, Mod+A, Escape), each list a column; a list opting out says why in the table. **Recommended**:
   yes; `OptionList` (a single choice) opts out of the extend rows.
4. **The words design's frame**: each domain word in `@molstar/ui` goes to the app layer (Struct\*'s viewer, or a
   package the apps share) or becomes generic (a placeholder's words, a form's labels given by the app); the SNFG and
   molecular icons move out with their two callers (Struct\*'s viewer, the model-archive extension). Drafted by the
   orchestrator, agreed at GATE 1 before any move. **Recommended**: yes.
5. **Adopters** (slice-3's B2): Struct\*'s scene tree takes `cascadeShown` (the novice pass's parent eye) and its views
   take `markChanged`; the acting legend and the grouped list: **none this slice** unless the authors name a use (an
   entry's eye on the canvas legend hiding what it lists; the snapshots or notes as a grouped list). **Recommended**:
   the cascade and the mark; the authors name the rest or leave them.
6. **PASSES inventories before it builds**: its first commit is the table of graphics' settings against Struct\*'s
   Canvas settings (shown, missing, hidden where not composed, disabled with the device's reason), read at GATE 1;
   what is missing built on the shared parts after. **Recommended**: yes.
7. **Struct\*'s `engine, default` size check fails on origin/master itself** (1402.1 kB gzip against 1393, from the
   render passes, `fa0d09748`; 1281.8 kB before the merge): not this branch's. **Recommended**: left to graphics'
   authors (filed in `packages/struct/TODO.md`); PASSES grows it by no more than its own settings' UI.
8. **The size budget** (from 270.5 kB, slice-4's close): the shell view at most +1 kB (NAMES' renames, GRAMMAR's
   keys); the stage view at most +1 kB; `headless models` and `commands alone` not grown; MOVES may shrink them (the
   icons out). **Recommended**: yes.
9. **Lanes at once**: three where they do not overlap, never two in one file. **Recommended**: yes.

## Testing strategy

- NAMES: the axe helper's rule in the existing accessibility tests (the shell, the stage, Struct\*'s viewer); a story
  sweep's medium test where it runs axe.
- GRAMMAR: the shared table as a `describe.each` over the lists, quick; Shift+↑↓ in a scrolled `VirtualList` in the
  browser tier (a real-layout case).
- SHEETS: the 27 CSS-reading tests that change read as their rule says, each rewritten to the rule, not the text.
- MOVES: the callers' tests unchanged in meaning; Struct\*'s and the model-archive extension's builds and tests.
- PASSES: Struct\*'s settings tests per setting (shown, hidden, disabled with its reason) on the testing canvas.
- ADOPT: Struct\*'s before-tests first (the scene tree's eyes, a view's rail button), then the change.

## Stages and lanes

### Stage 1: the checks and the sheets

- **NAMES** (`briefs/names.md`, strong): B1, the axe rule and what it reports. Owns `testing/axe.ts`, the dom spec's
  naming section, the controls it renames.
- **GRAMMAR** (`briefs/grammar.md`, strong): B2's table; `Tree`'s and `VirtualList`'s Shift+↑↓. Owns `selection/`'s
  tests and spec, `tree/`, `virtual-list/`.
- **SHEETS** (`briefs/sheets.md`, fast): the flattened sheets in the test setup; the filter removed. Owns the test
  setup, `testing/sheet.ts`, the CSS-reading tests.
- The words design drafted by the orchestrator (`../../design/domain-words.md`), beside the lanes.
- **GATE 1**: the words design agreed; PASSES' inventory read (PASSES runs its inventory in stage 1, alone in Struct\*'s
  canvas settings).

### Stage 2: the moves and Struct\*

- **MOVES** (`briefs/moves.md`, strong): the words design carried out, callers moved in the same change. Owns
  `icon/`, `stage/placeholders.tsx`, `forms/labels.ts`, their callers in Struct\* and the model-archive extension.
- **PASSES** (`briefs/passes.md`, strong): the missing settings built after GATE 1. Owns Struct\*'s canvas look and
  Canvas card.
- **ADOPT** (`briefs/adopt.md`, fast): the cascade, the mark, Gate 0's other adopters; Molecular Surface's Size row.
  Owns Struct\*'s scene tree and its views' registration.

### Stage 3: the authors' feedback (2026-12-07, `gaps.md` › The authors' morning feedback, every item decided)

- **FORMS-SWITCH** (strong): a group switched by its boolean as an explicit PD hint (core's `param-definition`, an
  optional info field, additive); ui's params form draws such a group as the on/off shape (its switch, its rows behind
  the sliders button, none while off); graphics' illumination group, and its shadow inside it, carry the hint, their
  few main rows `isEssential` (the rest under Advanced). Owns core's PD, graphics' `passes/params.ts`, ui's
  `forms/` and `components/params/`.
- **MENUS** (strong): the toolbar's menu levels on `ContextMenu`'s (one implementation), menu aim by the four-corner
  area for every flyout; every menu of the package with flyouts checked. Owns `components/toolbar/`,
  `components/context-menu/`.
- **VIDEO** (strong): MP4 is H.264 unless another codec is chosen (its label saying so): the sides rounded to even
  before H.264 is probed; past the browser's H.264, the H.264 WASM encoder; the saved file on the footer's row (Save
  again its `secondary`, an `x` to clear). Owns `extensions/video-export/` but `struct/run.ts`'s crop.
- **CANVAS** (strong, after FORMS-SWITCH): a person's background edit marked by the run's resolved origin; the
  checkers while transparent; `StructViewerSpec.canvas` (`effects`, `passes`, the full sets by default; the page host
  reads it); the effect order as one row opening a reorder list; illumination's "Turn on Illumination" reasons gone
  (its rows are behind its switch); Storage lists the kept theme, with Forget (the app tells the viewer what its page
  keeps). Owns Struct\*'s `features/canvas/`, `views/looks/`, `views/settings/`, the app's `theme.ts` and
  `compose.ts`.
- **STAGE** (fast): the bottom row's lift over overlay boxes removed (`setOverlayBox`, `bottomLift`: no other use;
  ui unreleased, no shim), `reserve` kept; Struct\*'s `followScaleBar` caller removed with it; the rail's hide button a
  panel icon by the rail's side. Owns `stage/`, `shell/rail-view.tsx`, Struct\*'s `scale-bar-box.ts`.
- **CROP** (strong, after VIDEO): a video's crop box rounded to even sides outward (inward only at the frame's edge);
  an Expand margin on the crop (images and video); an Auto-crop fitting the animation (the scene's bounding sphere as
  drawn for a spin or a rock, the union of sampled frames' drawn boxes for a story or a trajectory). Owns Struct\*'s
  `features/export/`, `views/export/`, the video's `struct/run.ts`.
- **ROWS** (fast, after CANVAS: both edit `spec.ts`): a tree row is data: `SceneOtherRowPart.compact` removed, PAE's
  compact body gone, every tree row audited for a row or a click that acts; the console's rail tab with the views at
  the top; the `command` icon for the command menu everywhere (the rail's corner, `view.open-commands`, Home). Owns
  Struct\*'s `spec.ts` (Other rows), `views/scene/scene-other-rows.tsx`, `commands.ts`, `views.tsx`, the
  model-archive and command-language extensions' viewer parts.
- Order: FORMS-SWITCH, MENUS and VIDEO together; then CANVAS, STAGE and CROP; then ROWS. MOVES still waits on GATE 1
  (the words design, not yet agreed) and runs beside the third wave when agreed (it touches `icon/` and Struct\*'s icon
  imports; ROWS only the command menu's icon name).

### Last stage: use, measure, finalize

- **GATE 2** (the look): the built stories and Struct\*'s and Seq\*'s viewers, 1440 and 800, light and dark, pointer,
  keys and touch; the browser cases.
- **FIXES** after GATE 2; **the novice pass**; **the measurements**; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the shell view, loaded first | `pnpm -C packages/ui size` | 270.5 kB at the slice's start; at most +1 kB (renames, the grammar's keys), bound 291 | 1 |
| the stage view | `pnpm -C packages/ui size` | 209.7 kB at the slice's start; at most +1 kB, bound 225 | 2 |
| headless models, commands alone | `pnpm -C packages/ui size` | not grown (217.2, 190.0 kB at the start; bounds 220, 193); MOVES may shrink them | each merge |
| Struct\*'s plugin, default | `pnpm -C packages/struct/plugin size` | grown by PASSES' settings UI only, its figure named in the report (the engine's row fails on origin/master, Gate 0 question 7) | 2 |
| a list's extend by Shift+↑↓ | `selection/_test/` (`test:perf`) | 0 B warm a step, counting the frame's own writes, not the ids array the port receives | 1 |
| the quick lane | `pnpm test:unit packages/ui` | grown only by the new tests' share; no test over a second | each merge |

Raised 2026-12-07 (the authors: "Raise to fit"): the stage view counted from 210.0 kB at +9 kB; the shell view from 271.0 kB at +2.5 kB, measured 273.508 (8 B over, recorded +2.6); both for MENUS' one menu level. The shell view raised again to +3 kB from 271.0 (the authors, for STAGE's rail icons,
measured 273.9).

## Order and parallelism

NAMES, GRAMMAR and SHEETS together (NAMES renames controls, GRAMMAR touches lists' keys, SHEETS the test setup;
a control in `tree/` NAMES would rename goes to GRAMMAR's brief). PASSES' inventory beside them, read-only. MOVES,
PASSES and ADOPT together after GATE 1 (MOVES touches Struct\*'s icon imports only; ADOPT its scene tree; PASSES its
canvas settings).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder.

## Known risks

- axe's `label-content-name-mismatch` is experimental: it may report names a person would accept; the exceptions go
  in the dom spec, never a rule turned off per test.
- MOVES changes imports in two packages outside `packages/ui`: their builds and tests at the merge; a new package (if
  the design picks one) is the orchestrator's (inventory, references).
- Struct\*'s engine size row already fails (Gate 0 question 7).

## Out of scope

Seq\*'s menus and keys; Struct\*'s viewer followups in its TODO other than the Size row and the effect order;
graphics' Element Symbol legend (filed for graphics' authors).

## Briefs to write

NAMES, GRAMMAR, SHEETS and PASSES' inventory after Gate 0; MOVES, PASSES and ADOPT after GATE 1; FIXES after GATE 2.

Re-planned 2026-12-07: Gate 0 agreed, its nine questions as recommended (the authors: "Yes, as recommended"); the
acting legend and the grouped list adopt nothing this slice (question 5: no use named); Struct\*'s engine size row
left to graphics' authors (question 7).
