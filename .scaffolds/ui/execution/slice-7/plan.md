# Plan: slice-7

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-7`. What a dense app lays out itself when it composes the package: the needs read against `master` in
[drafts/inventory.md](drafts/inventory.md), each restated as the package's own, with those dropped and why. Three
drafts: the toolbar line as items that yield by priority, with an activity after the tools, tool groups, a stretching
subject without a surface and a middle cut ([drafts/toolbar-line.md](drafts/toolbar-line.md)); views over and in place
of the content, a grid over the free rectangle, a marks layer, strips with a header and a cap, contributions by state
([drafts/stage-and-strips.md](drafts/stage-and-strips.md)); tabs, a bounded table, a zoomable drawing, a timed row for
several clocks, tree moves and paint, smaller parts and one count formatter in `@molstar/core`
([drafts/components.md](drafts/components.md)). At the close a third app keeps one line over its content whatever is
shown there, strips that open and close where they lie, and composes tabs, a table, a drawing and a timeline without
writing them; every part generic, every caller's behaviour unchanged.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` to `slice-6` | designs, layout, stage, menus, components, checks, canaries | closed 2026-12-05 to 2026-12-07, each with its record |
| `slice-7` | what a dense app composes | the line by priority, views over and in place, strips with headers, tabs, a table, a drawing, a timeline |

Seq\*'s side of the same needs (a link to a host's own objects, a section folded to a line, a small ring beside its
follower) is Seq\*'s scaffold's seventh slice; `repr`'s (the printer's rate, an implied id) is core's slice-4. The
three run beside each other and share no file.

## The designs

| Design | Lanes |
|---|---|
| [shell](../../design/shell.md) D3 by [drafts/toolbar-line.md](drafts/toolbar-line.md) | LINE |
| [shell](../../design/shell.md) D4–D7, D10 by [drafts/stage-and-strips.md](drafts/stage-and-strips.md) | STAGE, STRIPS |
| [components](../../design/components.md) C15–C26 by [drafts/components.md](drafts/components.md) | COUNT, TABS, TABLE, ZOOM, TIMELINE, SMALL, MOVE |

## How this work runs

- The method's loop with slice-1's to slice-6's fold-backs in it (`_method/`), the loop file beside this plan.
- Invariant from the app layer: every name read against a third app with another domain; the drafts restate the needs
  in the package's words and name no app; the review asks it of every public name.
- An app keeps its behaviour through a shared part's change: the line with only `tools`, `options` and `view` lays out
  as without priorities (a test at 13 widths); `place(…, 'replace')`, the bands and `arrangeGrid` under `beside` as
  built (Struct\*'s tests).
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.
  `@molstar/core` gains `formatCount`, an addition.
- Each lane's API is read by a second agent before its merge; Struct\*'s and Seq\*'s viewers' tests and builds run at
  each merge.

## Done when

- LINE: the fit by item priority (a property test: no width at which a higher-priority item has yielded more than a
  lower one); the activity after the tools, drawn while held, its width from the subject; tool groups; the subject on
  `SelectionSummary` with no surface and the host's button size; `CutText`'s middle cut (head, tail and count at three
  widths, headless); compact keeping four; the line without priorities unchanged at 13 widths; stage › 3.2.
- STAGE: `overFrame: 'none'` (the body alone, undimmed; Escape removes it); `overItem`; `replaceKeeps: 'chrome'` (the
  line, status row and bands kept, a DOM test); `contentInsets` under beside, over, a maximize and a kept replace;
  `grid(refs, shape)` and `arrangeGrid` even over the free rectangle under `over` (a test of a 2 × 2's cells); the marks
  slot under the chrome taking no pointer; `region.size` by side; a press focusing the canvas's group.
- STRIPS: `band.maxOpen` folding the oldest at its edge, said in `place`'s result; a band header with the edge's
  menu, fold and close, its folded form the header line; `order` as a state moving the tab only; a hidden then shown
  view keeping its fold, size and scroll (a test each).
- COUNT: `formatCount` with a test a form and three locales; the status line and the legend on it.
- TABS, TABLE, ZOOM, TIMELINE: each with its `_spec` (or its spec rows), its story, axe clean, keys tested; the table at
  50,000 rows capped at 1,000 and the drawing at 2,000 nodes in their quick cases' budgets.
- SMALL: the meter's mark and over-range, the legend's counts, `SwitchRow`'s type, the clock glyph, `record`, a
  command's values as rows, the form row that wraps, an empty-openable tree row.
- MOVE: a tree's move with a refusal and the keyboard Move to…, one `move` call a drop; `paintToggles` on the tree's and
  the legend's eyes.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

**Answered 2026-12-10** (the author: every question "as recommended", the mocks skipped: no MOCKS and no GATE 1's
playing; the drafts go into their designs as GATE 1's other half, before the lanes; U43 verified by SMALL and decided there).

1. **Scope** ([drafts/inventory.md](drafts/inventory.md)): every row marked "yes"; the dropped rows as the inventory
   says; MOVE and TIMELINE last and each cuttable at GATE 2 (MOVE to the TODO, TIMELINE to its marks and readout);
   two layouts as algorithms (nested circles, a layered graph) not in this slice: no part of the shared packages draws
   either, so they would be a public API with no caller here. **Recommended**: yes.
2. **Menus at a transformed root's scale** (U43): verify first whether the popover layer is misplaced under a CSS
   transform on an app's root; if it is, place the layer by the anchor's transformed box (a lane item in SMALL); else
   drop. **Recommended**: verify, then decide at GATE 1.
3. **The line by item priority** (L1) with the defaults giving the line's order without priorities.
   **Recommended**: yes.
4. **The activity after the tools** (L2), its width from the subject, drawn only while held. **Recommended**: yes.
5. **A replace that keeps the content's chrome** (S3) as the view's option (`replaceKeeps`), not a placement of its
   own. **Recommended**: yes. Alternative: a placement `in-place` beside `replace`.
6. **A band's header** (S9) as an option of the view's band (`band.header`), the little chrome the default.
   **Recommended**: yes.
7. **`formatCount` in `@molstar/core`** (C21), `en-US` by default. **Recommended**: yes.
8. **Names**: `activity`, `SelectionSummary`, `CutText`, `measureText`, `overItem`, `replaceKeeps`, `contentInsets`,
   `grid`, `marks`, `band.header`, `TabStrip`, `Table`, `ZoomView`, `paintToggles`, `HistoryModel.record`,
   `listValues`, `formatCount`. **Recommended**: as listed.
9. **Breaking entries**: none for `@molstar/ui` and Seq\* (never released, as slice-6); `formatCount` is an addition,
   so `.v6/plans/breaking-v6-changes.md` is not touched; one changelog entry file in `.v6/changelogs/`.
   **Recommended**: yes.
10. **The size budget** (from the slice's start, below): the stage view at most +6 kB (the line's fit, the activity and
    subject, `CutText`, `measureText`, the marks slot, the press's focus), the shell view at most +5 kB (the over item,
    the kept replace, the grid, the cap, the band header), `headless models` +1 kB, `commands alone` +0.5 kB (value
    rows); tabs, table and the drawing measured as entries of their own. **Recommended**: yes.
11. **The lanes and their order** (below). **Recommended**: yes.

## Testing strategy

- LINE: `lineFit` pure, a seeded property test; the line without priorities pinned; the subject's and `CutText`'s fit
  in jsdom with `measureText` headless; the story in the browser at 360, 800 and 1440 px.
- STAGE, STRIPS: the shell's model tests (placements, bands, registry, grid); a medium test where Struct\*'s viewer
  keeps its placements and grid under `beside`.
- TABS, TABLE, ZOOM, TIMELINE: keys and roles in jsdom, axe on the stories; quick allocation cases for the table's
  scroll (50,000 rows) and the drawing's pan (2,000 nodes); `zoomModel` pure with a property test (zoom about a point
  keeps that point).
- MOVE, SMALL: drags through pointer events in jsdom (marks, refusal, one call), Escape; the browser tier for the
  auto-scroll.
- COUNT: core's quick lane, every form, three locales.

## Stages and lanes

### Stage 0: the plan and the mocks

- GATE 0: this plan and the three drafts agreed.
- **MOCKS** (`briefs/mocks.md`, fast): the mocks the drafts name, in `Design/Mocks/`, crude on purpose.
- GATE 1: the mocks played; the drafts agreed into `shell.md` and `components.md`.

### Stage 1: the line, the stage, the strips, the count

- **LINE** (`briefs/line.md`, strong): L1–L6. Owns `stage/toolbar-line*`, `status/selection-bar*` and
  `status/selection-summary.tsx`, `components/cut-text/`, `styles/measure.ts`, stage › 3.2.
- **STAGE** (`briefs/stage.md`, strong): S1–S7, S11. Owns `shell/region-view.tsx`, `shell/placement-items.ts`,
  `shell/placements.ts`, `shell/free-rect.ts`, `shell/layout-ops.ts`'s grid, `stage/stage.tsx`'s slots and press,
  shell › 2.1 Placements and Docking, stage › 2.
- **STRIPS** (`briefs/strips.md`, strong): S8–S10. Owns `shell/bands.ts`, `shell/band-view.tsx`,
  `shell/view-registry.ts`, shell › 2.1 Bands and 2 Visible flags.
- **COUNT** (`briefs/count.md`, fast): C21 in core, its spec; the status line on it.
- `shell/shell-model.ts` and `shell/shell-types.ts` are touched by STAGE and STRIPS: STAGE's members first, STRIPS
  rebases on them (the briefs name the members each adds).

### Stage 2: tabs, the table, the drawing, the small parts

- **TABS** (`briefs/tabs.md`, strong): C15. **TABLE** (`briefs/table.md`, strong): C16. **ZOOM** (`briefs/zoom.md`,
  strong): C17. **SMALL** (`briefs/small.md`, fast): C22–C26, and U43 as GATE 1 answers it.
- GATE 2: the authors' look at stages 1 and 2 (the stories at 1440 and 800 px, light and dark, pointer, keys, touch).
- **FIXES** after GATE 2.

### Stage 3: the timeline, moves and paint

- **TIMELINE** (`briefs/timeline.md`, strong): C18. **MOVE** (`briefs/move.md`, strong): C19, C20.

### Last stage: use, measure, finalize

- **The novice pass** after stage 3; **the measurements**; GATE: last; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the stage view | `pnpm -C packages/ui size` | 214.8 kB at the slice's start; at most +6 kB, bound 225 | 1 |
| the shell view | `pnpm -C packages/ui size` | 274.1 kB at the slice's start; at most +5 kB, bound 291 | 1 |
| headless models | `pnpm -C packages/ui size` | 218.1 kB; at most +1 kB, bound 220 | 1 |
| commands alone | `pnpm -C packages/ui size` | 190.9 kB; at most +0.5 kB, bound 193 | 2 |
| tabs, table, drawing | `pnpm -C packages/ui size` (three entries, written by their lanes) | measured at their merge, bounds set at GATE 2 | 2 |
| a table's scroll; a drawing's pan | `table.quick.ts` (50,000 rows); `zoom.quick.ts` (2,000 nodes) | 0 B a row warm; 0 B a pan frame warm | 2 |
| the line's fit | `toolbar-line.quick.ts` | 0 B a resize warm (the measures kept) | 1 |
| the quick lane | `pnpm test:unit packages/ui packages/core` | grown by the new tests' share only; no test over a second | each merge |

## Order and parallelism

LINE, STAGE, STRIPS, COUNT together (STAGE's shell members before STRIPS'). TABS, TABLE, ZOOM, SMALL together after
GATE 1 (the table's header and SMALL's legend take COUNT's formatter: after COUNT's merge). TIMELINE and MOVE after
GATE 2, together (playback and the tree).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `packages/ui/_measure/`,
`packages/ui/scripts/icons.mjs` and its generated list, `.scaffolds/ui/_checks/`, this work folder.

## Known risks

- The line's measured widths in jsdom are zero: the fit's tests feed widths; the measure is proven in the browser tier.
- A middle cut by canvas metrics differs from the DOM's by subpixels: the cut keeps a 2 px slack.
- A replace that keeps the chrome touches the region's maximize, which Struct\*'s viewer uses: its tests run at STAGE's
  merge.
- Seq\*'s viewer's size rows (default 1,605.8 kB, minimal 1,133.0 kB) fail on the base: named in every report, Seq\*'s
  seventh slice's to settle.

## Out of scope

Two layouts as algorithms; column reorder and editing in the table; tabs dragged between strips; a saved "layout as…"
(D11's Not here); a list reordered by drag (built).

## Briefs to write

MOCKS after GATE 0; LINE, STAGE, STRIPS, COUNT after GATE 1; TABS, TABLE, ZOOM, SMALL after COUNT's merge; TIMELINE,
MOVE and FIXES after GATE 2.

## Re-plan 2026-12-11

Paused 2026-12-10 by the author; resumed 2026-12-11 ("Yes, resume it"). The base gains the shared-needs branch (core's
slice-4, Seq\*'s seventh slice, master's bond orders). The authors answered two questions ("Yes, go ahead"): **(1)**
over and in place are drop targets (U44), reversing docking L2's "over the content is not a drag target" and shell
D4's "never a drop target"; **(2)** a view over the content without a frame is a card (S1, `overFrame: 'card'`).
Their rule over all of it: views, placements and runtime modules are configurable and composed by the app, each with
one default; shared state (selection, hover, history, the address) is never configurable; a module adds its controls
only when it loads.

- **New needs** ([drafts/inventory.md](drafts/inventory.md), its re-plan table): U44 a view's handle starts the
  shell's drag, Over and In place on the content's compass (DOCK); U45 a placed view's docked home (DOCK); U46 a tree
  filter keeping ancestors with kept/total counts (MOVE); U47 `placements.first` (DOCK); U48 every contribution point
  registers with an undo or takes a reactive list (LINE for the line's points; STRIPS for views, bands and rail items,
  whose registry it owns).
- **Widened**: S1 the card (STAGE); S4 the line's and status row's heights in `contentInsets` (STAGE); S7 a share of
  the free rectangle (STAGE: it owns `region-sizing.ts`); S9 a band header's tone and ink over a dark stage (STRIPS);
  S2 the over item's face a drag handle (DOCK); C17 the transform as a state, a double-click fits, the range the
  caller's (ZOOM); C20 over plain row lists (MOVE).
- **A lane added**: **DOCK** (`briefs/dock.md`, strong): U44, U45, U47, S2's handle; after STAGE's merge (it owns
  `shell/dock-targets.ts`, `shell/dock-session.tsx`, `placements.ts`'s press order), beside stage 2's lanes.
- **Order**: LINE, COUNT, STAGE, STRIPS together; then TABS, TABLE, ZOOM, SMALL and DOCK; then TIMELINE, MOVE; GATE 2
  after all of them (the author's ask: every lane before the look).
- **Designs**: `shell.md` (D4's drop rule, S1's card, S4, S7, S9, U44, U45, U47, U48), `docking.md` (L2's drop rule),
  `components.md` (C17, C20, U46).
