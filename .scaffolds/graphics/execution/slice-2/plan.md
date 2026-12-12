# Plan: slice-2

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-2`. Two long tasks of a large page store ([sources](../../sources/README.md#long-tasks)): a hover of a few
slots spends most of its time averaging every slot's marker (G2: 207 ms of 252 ms at 2.1 M particles), and the store's
first members and first merged renderable each block a frame (G3: ~60 ms a member made, 70–120 ms the first renderable,
at 2 M particles). At the close a mark costs what it marks, proven by a doubling, and the first update yields between
members, its longest synchronous span bounded. Drafts: [drafts/mark-by-count.md](drafts/mark-by-count.md),
[drafts/paced-members.md](drafts/paced-members.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` | the leak | a store's dropped object released by the sphere raster |
| `slice-2` | long tasks | a mark costs what it marks; the first members and renderable paced |
| `slice-3` to `slice-5` | in place, options, edges | the status page's table |

## The designs

| Design | Lanes |
|---|---|
| [marking](../../design/marking.md), [page-store](../../design/page-store.md) by [drafts/mark-by-count.md](drafts/mark-by-count.md) | MARK |
| [page-store](../../design/page-store.md) by [drafts/paced-members.md](drafts/paced-members.md) | PACE |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0; slice-1's fold-back applied.
- The manifest's §graphics-cost-by-change: each lane's proof is a doubling in the quick lane, the time under the heavy.
- PACE starts with a profile (item 1), and its fix is agreed at GATE 1b from it: the cost's split is not known yet.

## Done when

- MARK: a mark of k slots on a store of N and of 2N reads the same number of marker entries (a counting test), and its
  average is exact against `getMarkersAverage` over a seeded sequence of actions (the earlier code kept as the oracle);
  `getMarkersAverage` is no longer called by a partial mark of the store.
- PACE: the first update of a store of M targets yields to the runtime between members (a quick test counting yields);
  the first merged renderable's cost split and its fix as GATE 1b agreed; a heavy `itWithin` bound on the longest span.
- The checks pass: the repository's and the instance's.

## Gate 0

1. **G2's mechanism** (mark-by-count M1): the store keeps a count of its marked entries, updated by each range it marks
   or clears (`addMarkerInstanceCounts`' pattern, one group an instance), and `Visual.mark` reads the average from a
   count where the values carry one. **Recommended**: yes.
2. **Public API: `Visual.mark`'s values gain an optional `markedCount: ValueCell<number>`** (beside
   `markerInstanceCounts`), used where present. `Visual` is exported by `@molstar/graphics/repr/visual`. **Recommended**:
   yes, optional and additive; every other visual unchanged. Alternative: the count kept inside the store, `Visual.mark`
   not touched (the store computes its own average after the call: the same pass avoided, a second path to keep).
3. **G3's first step** (paced-members P1): yield between members (`ctx.runtime`'s update between `createTargetMember`
   calls), and measure the first renderable's parts before choosing its fix. **Recommended**: yes.
4. **Public API**: none for G3 unless GATE 1b finds one (then asked there).

## Testing strategy

- MARK: a counting test (entries read by a mark, by a spy on a wrapped marker array or the count's updates) at N and 2N;
  the oracle sweep, seeded, actions and ranges random, average and status equal to the earlier code's.
- PACE: a quick test with a stub runtime counting `update` calls between members; the profile in the heavy lane (a
  Node run of a 2 M-particle synthetic list, the spans by `UserTiming`); the bound by `itWithin`.

## Stages and lanes

### Stage 0: designs

- The loop filled; both drafts and this plan agreed at GATE 0.

### Stage 1

- **MARK** (`briefs/mark.md`, strong): mark-by-count M1–M3. GATE 1a: the doubling and the oracle.
- **PACE** (`briefs/pace.md`, strong), after MARK's merge (both touch `target/paged.ts`): P1 the yields, P2 the profile.
  GATE 1b: the profile read, the renderable's fix agreed (a re-plan line), P3 in the same lane.

### Last stage

- The measurements; FINALIZE. No novice pass: nothing drawn changes (a hover's mark draws as before).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a hover's mark | `paged-mark-cost.test.ts` (quick doubling; heavy `itWithin` at 2 M slots) | entries read independent of N; under 5 ms at 2 M | 1 |
| the first update's longest span | `paged-first-update.test.ts` (heavy `itWithin`, a synthetic 2 M-particle list of 50 targets) | no member's span over 50 ms; set from P2's profile at GATE 1b | 1 |

## Order and parallelism

MARK then PACE (one file, `target/paged.ts`). Core's and ui's slices may run beside.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- A writer of the store's markers that forgets the count: every writer listed in M2 (the store's clears at
  `paged.ts:801–812`, `layoutCopyMarkers`, `spreadTemplateMarks`, `markStore`); the oracle sweep includes updates that
  write pages while marked.
- `gl/renderable/merged.ts` is at its size baseline (3570 lines): PACE's renderable fix moves code out, never grows it.

## Out of scope

The copies' markers (`copy-markers.ts`: already counted, `markedCount`); marking's edges (slice-5).

## Briefs to write

MARK and PACE written; PACE's P3 written into its brief at GATE 1b.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 as recommended, questions 1–4, the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.

Re-planned 2026-12-12 at GATE 1b (the profile read, under the author's standing word): the longest span was the
page writes (79 ms of 84 at 2M particles, 50 targets), not the first renderable (47 ms on Dawn, under 50): P3 yields
between pages while nothing of the store is drawn; `merged.ts` grows no logic.
