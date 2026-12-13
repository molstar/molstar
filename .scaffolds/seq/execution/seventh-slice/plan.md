# Plan: the seventh slice

The loop is [loop.md](loop.md) (the close-out's, its fold-backs in it); the items are [checklist.md](checklist.md).

Work id `seventh-slice`. What a host that is not a structure viewer still wires or draws itself, read against
`master` in [drafts/inventory.md](drafts/inventory.md), with the needs dropped and why. The structure link's mechanism
over a host's own objects, the structure link its first caller ([drafts/host-link.md](drafts/host-link.md)); a section
folded to one line ([drafts/section-line.md](drafts/section-line.md)); a small ring beside the linear section it leads
([drafts/ring-beside.md](drafts/ring-beside.md)). Region reads at a genome's scale are there (S4); values following a
host's signal in place (S6) is a data-store question, carried. At the close a host links its own objects with one call
and two maps, and shows a genome's ring and its region in one short band whose sections fold to lines; Struct\*'s link
unchanged. `@molstar/ui`'s seventh slice and core's slice-4 run beside this one; none shares a file with it.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| first to sixth slice, close-out | version 1, the scaffolds | closed, each with its record |
| after-v1 | carried work | a draft (2026-11-24), not started; this slice does not take its items |
| seventh-slice | a host's own objects | the host link, the folded section, the ring beside its region |

## The designs

| Design | Lanes |
|---|---|
| [structure-syncing](../../design/structure-syncing.md) by [drafts/host-link.md](drafts/host-link.md) | LINK |
| [layouts](../../design/layouts.md) by [drafts/ring-beside.md](drafts/ring-beside.md) | BESIDE |
| [track-groups](../../design/track-groups.md) by [drafts/section-line.md](drafts/section-line.md) | FOLD |

## How this work runs

- The close-out's loop (`loop.md` beside this plan), every lane reviewed by a second agent.
- Seq\* was never released: an API follows its design, no break recorded; the language's version moves to `0.12.0`
  (three section fields), its readers' tests updated.
- Struct\*'s plugin keeps `linkStructure` as is: its tests and the struct-viewer's sequence panel run at LINK's merge.
- No host's words in the packages: the stories' fake objects are generic ("items", "regions").

## Done when

- LINK: `linkHost` with `HostSide`, `HostMap`; `linkStructure` on it with its tests unchanged; a test a guarantee
  (echo both ways, a stale hover, the size gate, a pending map re-sent, the disposer) over a fake host whose targets
  are arrays (one to many); the story `Features/Host link`; viewer › Host link.
- BESIDE: a rings section beside its follower at its height (a test of the layout's boxes), no title or labels by
  default; a press on the ring centres the window and a drag on its arc pans it (behavior tests); the story
  `Features/Ring beside its region`; core › Section layouts and Rings layout, viewer › Behaviors.
- FOLD: a folded section of 24 px with its inline header (a test of the draw list's header and height), the chevron
  and the menu's Fold, folds as session state; the mock's story; core › Track groups.
- The language at `0.12.0`, the describing docs regenerated; `features.md` rows added and done; the edge cases each
  lane meets named.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

**Answered 2026-12-10** (the author: every question "as recommended", the mocks skipped: no MOCK and no GATE 1's
playing; the drafts go into their designs as GATE 1's other half, before the lanes).

1. **Scope** ([drafts/inventory.md](drafts/inventory.md)): S1, S5, S7 in; S4 dropped as there (its fixtures in the
   TODO's region-read follow-ups); S6 carried to the TODO with its trigger (a second host asking for values that follow
   a clock); S2, S3, S8 and S20 dropped as the inventory says. **Recommended**: yes.
2. **The link's shape** (H1): `linkHost<T>(viewer, side, map, options)` with the host's own target type and the echo
   test by value the host's; `linkStructure` one caller, unchanged outside. **Recommended**: yes.
3. **A ring beside its follower** (B1, B2): a section's `beside: 'start'` laid in its follower's band at its height; a
   press on the ring centres the window. **Recommended**: yes. Alternative: a navigator kind of its own in place of a
   rings section beside.
4. **Names**: `linkHost`, `HostSide`, `HostMap`, `structureMap`, `section.collapsed`, `section.beside`, `height:
   'follower'`. **Recommended**: as listed.
5. **The language to `0.12.0`** for `collapsed`, `beside` and `height: 'follower'`. **Recommended**: yes.
6. **The size rows** (answered 2026-12-10, the author: "we can just increase the limit"): the base was over every
   target by `@molstar/core/repr`'s growth (measured 336.4, 1,069.2, 1,731.7 and 1,257.4 kB); the targets raised to
   348, 1,100, 1,790 and 1,300 kB in this branch, uncommitted, the reason in `sizes.mjs` and the design. This slice at
   most +3 kB on default and minimal, +1 kB on headless.
7. **The lanes**: LINK, FOLD and BESIDE (LINK owns `viewer/src/link-*`; FOLD the tracks and text layouts' sections and
   the viewer's folds; BESIDE the section layout's placement, the rings layout's beside form and the `window`
   behavior's press); FOLD and BESIDE both touch the language and the section layout: FOLD first, BESIDE after its
   merge. **Recommended**: yes.

## Testing strategy

- LINK: the structure link's tests run unchanged against the moved mechanism (a pure move first, then the generic
  type); a fake host's tests for each guarantee, its targets arrays (one to many); the quick case
  `link-structure.quick.ts` not grown.
- FOLD: the draw list's header text and height; keys and the chevron in jsdom; the story's twin headless.
- BESIDE: the layout's boxes (the ring at its follower's height, the tracks after it, the label column after the
  ring); the window's press and drag on the beside ring through the behavior's tests; the story's twin headless.

## Stages and lanes

### Stage 0: the plan and the mocks

- GATE 0: this plan and the three drafts agreed.
- **MOCK** (`briefs/mock.md`, fast): `Design/Mocks/Folded sections`, `Design/Mocks/Ring beside its region`.
- GATE 1: the mocks played; the drafts agreed into their designs.

### Stage 1: the lanes

- **LINK** (`briefs/link.md`, strong): H1–H3.
- **FOLD** (`briefs/fold.md`, fast): F1–F2.
- **BESIDE** (`briefs/beside.md`, strong): B1–B3, after FOLD's merge.
- GATE 2: the authors' look at the stories (Host link, Folded sections, Ring beside its region) and Struct\*'s
  sequence panel.

### Last stage: use, measure, finalize

- **FIXES** after GATE 2; **the novice pass**; **the measurements**; GATE: last; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| reading a spec | `pnpm -C packages/seq/core size` | 336.4 kB; at most +0.5 kB (three fields), target 348 | 1 |
| headless rendering | same | 1,069.2 kB; at most +1 kB, target 1,100 | 1 |
| the viewer, default; minimal | same | 1,731.7 and 1,257.4 kB at the start; at most +3 kB each, targets 1,790 and 1,300 | 1 |
| the link's hover | `link-structure.quick.ts` | not grown | 1 |
| a frame with a beside ring | the tracks layout's quick case, a 24-block ring beside three tracks | the frame's allocation as a stacked ring's | 1 |

## Order and parallelism

LINK and FOLD together; BESIDE after FOLD's merge. `@molstar/ui`'s and core's slices beside it, no common file.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `.v6/changelogs/`, `packages/seq/TODO.md`, `.scaffolds/seq/design/features.md`,
`.scaffolds/seq/_checks/`, this work folder.

## Known risks

- A press on the beside ring that moves the window against a press that selects on a stacked ring: the beside form is a
  navigator, the stacked ring keeps its press (a test of each).
- The follower's label column after the ring: a section header's menu and its hit areas move with it.

## Out of scope

S6 (values in place); the after-v1 draft's items; moving the models and the link into the core (the TODO's headless
entry line: its own work).

## Briefs to write

MOCK after GATE 0; LINK and FOLD after GATE 1; BESIDE after FOLD's merge; FIXES after GATE 2.

## Re-plan

- 2026-12-10: FOLD's field is `section.folded`, not `section.collapsed` (Gate 0's name 4): the language already has
  `section.collapsed`, the pieces the `section.collapse` command switches to. Renamed as recommended (the coordinating
  session: "go as recommended"); the author may still override it.
- 2026-12-10, after GATE 2's look: BESIDE cut and reverted (`f6e08ce05`, `27e7ec481`). The author: "the idea was that
  the ring will be the genome view, and the tracks could be a particular sequence etc. and the whole seq* thing is
  composable anyway and everything has address, etc.. so app-level syncing was the default". S7 is two views (a viewer
  with a small rings section, a viewer of tracks) laid side by side by the application and linked by it where it wants;
  the draft read the ring as the tracks' navigator, which the need never said. The language stays at `0.12.0` for
  `section.folded` alone.
