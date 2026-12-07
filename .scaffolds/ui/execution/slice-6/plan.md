# Plan: slice-6

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-6`. What slice-5 carried, and the authors' open questions. The checks the tests share prove they can
see (slice-5's B1): axe's helper, the allocation guard and the test sheets' parse each get a canary, a planted case
inside the real composition it guards (the shell's root, Struct\*'s viewer) that fails when the check reports nothing.
The authors' seven open questions are answered at Gate 0 and the answers built: the keys at a list's ends, a select's
focus on open, the key captions, a partly hidden parent's eye, an eye's name and its pressed state, the inspector
header's eye, and the screen-effects extension in Struct\*. Slice-5's residue is closed: Struct\*'s scene tree split
below 800 lines, its tests' shared helper, the video export's two nits, the effect order's in-flight undo, two
order-dependent flakes. At the close, every shared check fails on its canary when blinded, no open question of slice-5
stands, and no flake is known in the quick lane.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (closed 2026-12-05) |
| `slice-1` | the layout | the split, edge containers, chosen views and locks, folds, the drag, Move to, undo, resets (closed 2026-12-06) |
| `slice-2` | the main area and the stage | `over` and the free rectangle, placements, bands, the toolbar line, chrome slots, the keeper (closed 2026-12-06) |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar, the selection bar, find, the pick path, contexts, the ladder (closed 2026-12-06) |
| `slice-4` | components | C1–C14 (closed 2026-12-07) |
| `slice-5` | checks, words, adoption | names and the grammar checked, the domain words moved out, Struct\*'s render passes and the authors' feedback (closed 2026-12-07) |
| `slice-6` | canaries and the open questions | every shared check with its canary; slice-5's questions answered and built; its residue closed |

## The designs

| Design | Lanes |
|---|---|
| [menus and selection](../../design/menus-and-selection.md) (the keys at a list's ends; a select's focus on open) | QUESTIONS |
| [components](../../design/components.md) (the eye: its name, its pressed state, a partly hidden parent) | QUESTIONS |
| slice-5's fold-back (B1) and carried items (`../slice-5/fixes.md`, Carried) | CANARIES, RESIDUE |

## How this work runs

- The method's loop with slice-1's to slice-5's fold-backs in it (`_method/`), the loop file beside this plan.
- A check proves it can see ({#check-sees}); the re-review names the orchestrator's calls one by one.
- An app keeps its behaviour through a shared part's change; its look or behaviour differences are asked.
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.

## Done when

- CANARIES: axe's helper, the allocation guard and the test sheets' parse each have a canary test in the real
  composition (the shell's root and Struct\*'s viewer for axe), failing when the check is blinded (shown by a test
  that blinds it); a change to the test setup runs them.
- QUESTIONS: each of Gate 0's answers built where it lands (ui's selection, select, key captions, eye; Struct\*'s
  inspector header; the screen-effects extension in Struct\* or its filed reason), each with a test failing on its
  parent, the design or spec saying the rule.
- RESIDUE: `scene-tree.ts` under 800 lines (its picking in `scene-pick.ts`); one `rowsUnder` for Struct\*'s and the
  extensions' tests; the saved line naming both sides' cut; the restore calling the story model's `sync` through its
  type; the effect order noticing an undo while a move is in flight; the two flakes found and fixed (or each pinned to
  its cause and filed).
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

1. **The lanes and their order**: CANARIES, QUESTIONS and RESIDUE together (they touch different files; QUESTIONS'
   eye items and RESIDUE's scene tree both in Struct\*'s viewer: the scene tree is RESIDUE's, the eye's look
   QUESTIONS'). **Recommended**: yes.
2. **Shift+Home and Shift+End**: moves (as now) or the range to the list's ends (as most desktop lists).
   **Recommended**: the range to the ends, every list by the grammar's table.
3. **A select opening**: the focus on its search (as now) or on its current option, typing reaching the search.
   **Recommended**: on the current option; typing goes to the search.
4. **The key captions** ("⌘F", "⌘K" under the key exception): kept, or named "Search", "Commands" with the keys in
   `aria-keyshortcuts`. **Recommended**: named by their words, the caption a hint.
5. **A partly hidden parent's eye**: reads hidden (the tree spec's two states) or a third, mixed state.
   **Recommended**: the two states as now; the row's line says "some hidden".
6. **An eye's name and `aria-pressed`**: both encode the state ("Show X", pressed while hidden), or a constant name
   ("Visibility of X") with `aria-pressed` alone (WAI-ARIA's toggle practice). **Recommended**: the constant name,
   in ui's legend and Struct\*'s eyes together.
7. **The inspector header's eye**: reads its node's own state, or the row's (the cascade's). **Recommended**: the
   row's, the same as the tree.
8. **The screen-effects extension's effects and shader backgrounds in Struct\***: a generic effects section in the
   Canvas settings composed from the extension, or filed for Struct\*'s authors. **Recommended**: filed (two app
   dependencies; Struct\*'s own plan).
9. **The size budget** (from 271.3 kB and 214.0 kB, slice-5's close): the shell view and the stage view at most
   +1 kB each; `headless models` and `commands alone` not grown. **Recommended**: yes.

## Testing strategy

- CANARIES: each canary a quick test beside its check; a medium test where the composition is a whole viewer.
- QUESTIONS: the grammar's table gains the rows Gate 0 changes; the eye's name in the legend's and Struct\*'s tests;
  the browser tier for a select's focus on open where a scroll is involved.
- RESIDUE: the split a pure move (no behaviour change, the tests unchanged); each nit with a test failing on its
  parent; a flake reproduced by its file order first (`--sequence.shuffle` with a seed), then fixed.

## Stages and lanes

### Stage 1: the lanes

- **CANARIES** (`briefs/canaries.md`, strong): B1's canaries. Owns `testing/` (ui), the test setup, Struct\*'s
  accessibility tests.
- **QUESTIONS** (`briefs/questions.md`, strong): Gate 0's answers 2–8. Owns `selection/`, `components/select/`, the
  key captions, the eye (ui's legend, Struct\*'s Scene eyes and inspector header).
- **RESIDUE** (`briefs/residue.md`, fast): the split, the helper, the nits, the flakes. Owns Struct\*'s
  `views/scene/scene-tree.ts` and `scene-pick.ts`, the video export's `struct/`, Struct\*'s `features/canvas/`'s effect
  order, the flakes' files.
- **GATE 1**: the authors' look at what QUESTIONS changed.

### Last stage: use, measure, finalize

- **FIXES** after GATE 1; **the measurements**; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the shell view | `pnpm -C packages/ui size` | 271.3 kB at the slice's start; at most +1 kB, bound 291 | 1 |
| the stage view | `pnpm -C packages/ui size` | 214.0 kB at the slice's start; at most +1 kB, bound 225 | 1 |
| headless models, commands alone | `pnpm -C packages/ui size` | not grown (217.4, 190.2 kB; bounds 220, 193) | each merge |
| the quick lane | `pnpm test:unit packages/ui` | grown only by the new tests' share; no test over a second; no flake | each merge |

## Order and parallelism

CANARIES, QUESTIONS and RESIDUE together; never two in one file (QUESTIONS' eye in Struct\*'s scene view and RESIDUE's
scene tree: the brief names each one's files).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder. A shared Struct\* test helper's export entry is the orchestrator's.

## Known risks

- A canary that plants in the real composition may itself depend on jsdom's layout: each canary says what it reads.
- Struct\*'s engine size row fails on the base (since origin/master's merge): named in every report, not a lane's.

## Out of scope

New components; Seq\*'s menus and keys; Struct\*'s viewer followups in its TODO.

## Briefs to write

CANARIES, QUESTIONS and RESIDUE after Gate 0; FIXES after GATE 1.

Re-planned 2026-12-07: Gate 0 agreed, its nine questions as recommended (the authors: "as recommended, start slice 6");
the screen-effects extension in Struct\* filed for its authors (question 8).

Re-planned 2026-12-07: a range's count said, through one shared announcer in `@molstar/ui` (the authors, asked at
GATE 1: "Yes, add it"): lane ANNOUNCE, before GATE 1's look.

Raised 2026-12-07 (the authors: "Raise to +2"): the shell view's budget +2 kB from 271.3 kB, for the shared
announcer (about 1.1 kB on the shell's path; the slice at +1.7).

Raised again 2026-12-07 (the authors: "Raise to +2.5"): the shell view +2.5 kB from 271.3 kB, for the announcer's
modal rules (measured 273.7).

Raised again 2026-12-07 (the authors: "Raise to +3"): the shell view +3 kB from 271.3 kB, for Clear selection's
`square-dashed-x` glyph (measured 274.0).
