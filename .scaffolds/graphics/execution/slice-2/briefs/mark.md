# Lane MARK: a mark of the page store by its marked count

**Model**: strong (marking's aggregates feed every pass that reads them). **Base**: this slice's branch at the
orchestrator's head (`git reset --hard <slice branch>` first; `git log --oneline -1` shows slice-1's merge or later;
stop otherwise). Branch `graphics/slice-2-mark`. Nothing beside you.

**Why**: slice-2, stage 1; [drafts/mark-by-count.md](../drafts/mark-by-count.md) M1–M3, Gate 0's answers to questions
1 and 2.

**Read first**: the draft whole; [marking](../../../design/marking.md) › Decision; `repr/visual.ts` (`Visual.mark`),
`geo/geometry/marker-data.ts` (`getMarkersAverage`, `addMarkerInstanceCounts`), `core/util/marker-action.ts`
(`getPartialMarkerAverage`, `applyMarkerAction`), `target/paged.ts` (`markValues`, `mark`, `markStore`, `update`'s
markers, `spreadTemplateMarks`, `layoutCopyMarkers`); the manifest's §graphics-cost-by-change.

**Items**, a commit at each:

1. **M1**: `markedCount` optional in `Visual.mark`'s values, kept by range, the average from it. Proof:
   `visual-mark-count.test.ts`: the average equals `getMarkersAverage`'s after each of a seeded sequence; fails on the
   parent (no count kept).
2. **M2**: the store's `markValues` carry it; every writer listed in the draft keeps it. Proof: `paged-mark-cost.test.ts`
   (quick): entries read by a mark of 4 slots equal at N and 2N; the oracle sweep over the store's actions and updates.
3. **M3**: the oracle (the earlier average) kept in the test until the next close. Proof: the sweep.
4. **The spec**: `particle-store.md` › Marking and a `marking.md` › Markers section (the rule: an average from a count
   where kept). Proof: the files.

**How**:
- **its predecessor as the oracle**: `getMarkersAverage` over the layer after each action, byte-equal averages;
- **its performance representative**: the doubling (quick) and `itWithin` at 2 M slots (heavy).

**Where**: a worktree on `graphics/slice-2-mark`. Touches `repr/visual.ts`, `geo/geometry/marker-data.ts`,
`target/paged.ts`, the tests, the two spec files. Hot files never staged (the plan's list). Never touch the network.

**Checks**: `pnpm test:unit packages/graphics`; `pnpm test:heavy packages/graphics/src/repr/particles` (the bound);
`npx tsc -b --force` once, then `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; the instance's
checks.

**Commit as you go.** **Stop when** green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; items with proofs; checks with exit codes and counts; the hover's mark at 2 M
before and after; every composer of `Visual.mark` (search) and whether it changes; the changelog text; drift, gaps,
followups.
