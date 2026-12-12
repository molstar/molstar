# Plan: slice-1

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-1`. A slot list's next version reports a page rebuilt with other targets alone
(`ParticleList.withTargets`: the same particles, another `targetMapping`) as removed and added, so its consumer writes
it again and drops what it held by its slots (M1, [sources](../../sources/README.md)). At the close such a page is
reported as `retargeted`: kept, its consumer told only that its targets changed. One draft,
[drafts/retargeted-pages.md](drafts/retargeted-pages.md). The graphics scaffold's `slice-3` builds on it (the page store
replacing a changed target's geometry in place) and waits for this slice's merge.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` | retargeted pages | a page whose targets alone changed kept by the next version |

## The designs

| Design | Lanes |
|---|---|
| [slot-lists](../../design/slot-lists.md) by [drafts/retargeted-pages.md](drafts/retargeted-pages.md) | RETARGET |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0; one lane, run in place by the orchestrator, reviewed by a fresh
  agent before its tick.
- The manifest's §model-change-classes: the class is the model's, named once, read by every consumer.

## Done when

- `ParticleSlots.create` reports a page rebuilt by `withTargets` at the same start as `retargeted`, neither added nor
  removed nor posed; `withPoses` still `posed`; other lists added and removed (model tests, failing on the parent where
  they should).
- Every consumer of `ParticlePagesChange` found (one: the graphics page store, `target/paged.ts`) and correct with the
  new class: until the graphics slice-3 lands, the store treats a retargeted page as no page change (its slots, poses
  and layers are the same; a changed `ParticleTarget` still resets it there).
- `packages/model/_spec/model.md` §5 (Slot lists) states the classes; the design's row resolves.
- The checks pass: the repository's and the instance's.

## Gate 0

1. **Public API, `@molstar/model`: `ParticlePagesChange` gains `retargeted: readonly ParticlePage[]`** (pages whose
   particles and poses are the same and whose `targetMapping` alone changed). **Recommended**: yes. Alternative: such
   pages counted as `posed` (no new field; the page store then writes them again, still no reset).
2. **What "the same particles" is**: the new page's list of the same line of moves as the old one's with an identity
   move (`Particle.getMove`), the same count, not of the same poses' line. **Recommended**: yes (by identity, no pass
   over the particles).
3. **No fold-back at the close** (this run, the author's word). As stated.

## Testing strategy

- Quick, `particle-slots.test.ts`: a page by `withTargets` retargeted; by `withPoses` posed; a `withTargets` of a
  `withPoses` (both) posed and retargeted? (the draft's table says which); another list added and removed; the
  graphics store's tests unchanged.

## Stages and lanes

### Stage 0

- The loop filled; the draft and this plan agreed at GATE 0.

### Stage 1

- **RETARGET** (`briefs/retarget.md`, strong): R1 the class, R2 the consumer, R3 the spec. GATE 1: the workspace's
  quick lane.

### Last stage

- FINALIZE (the loop's), the fold-back as the author decided for this run.

## Measurements

None: a version's diff stays by identity.

## Order and parallelism

One lane. The graphics scaffold's `slice-2` may run beside it (no shared file); graphics `slice-3` after it.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/model/TODO.md`, this work folder.

## Known risks

- A page both posed and given other targets: the draft's table settles its class (posed: its consumer writes it again,
  which covers its targets too).

## Out of scope

The page store's replacement of a changed target in place (graphics' `slice-3`).

## Briefs to write

RETARGET written; re-read at GATE 0.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 (the author: "Yes, as recommended"): questions 1–2 as recommended; the draft agreed.
Question 2 built by identity of the arrays the move line keeps (a page by `withTargets` shares its coordinates and
rotations with the page it replaces): the identity move without a matrix compared.
