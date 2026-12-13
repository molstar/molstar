# Plan: slice-1

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-1`. A page store that resets (a document opened after another, a changed target, grown props) leaves the
sphere raster's buffers for the object it dropped: the object is never marked disposed, so the pass never releases its
kernels, and its bound set keeps the old renderable (need G1, [sources](../../sources/README.md#resources)). At the
close, every render object the store lets go is marked disposed, and the device's storage buffers created minus
destroyed return to their baseline over reset cycles. One draft, [drafts/dispose-on-drop.md](drafts/dispose-on-drop.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` | the leak | a store's dropped object released by the sphere raster |
| `slice-2` | long tasks | a mark costs what it marks; the first members and renderable paced |
| `slice-3` | in place | a target's geometry replaced in place; text in screen pixels |
| `slice-4` | options | the store's transform; picks optional; zoom about the pointer; a value drawn that frame |
| `slice-5` | marking's edges | edges per object, ghost edges by their strength (design first) |

## The designs

| Design | Lanes |
|---|---|
| [page-store](../../design/page-store.md) by [drafts/dispose-on-drop.md](drafts/dispose-on-drop.md) D1 | RELEASE |
| [sphere-raster](../../design/sphere-raster.md) by [drafts/dispose-on-drop.md](drafts/dispose-on-drop.md) D2 | RELEASE |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0: one lane, strong model, its merge running the whole workspace's
  quick lane and the WebGPU job's lane on Dawn.
- The manifest's §graphics-counted-resources: the proof is the device's count.

## Done when

- RELEASE: `reset()` and `createPool` mark the object they drop disposed (`state.disposed`); a quick test shows the old
  object disposed after an update that resets; a Dawn test opens two lists in turn N times on one canvas and the
  storage buffers created minus destroyed return to their count after the first open (the four labels of the evidence
  among them); the test fails on the parent.
- `packages/graphics/_spec/particle-store.md` exists with its Resets section (the rule D1), and `sphere-raster.md`
  with its Kernels section; the designs' rows resolve and leave `pending`.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`).

## Gate 0

1. **The fix** (D1): the store marks every object it drops disposed, as `Visual.destroy` does. **Recommended**: yes.
2. **A second guard in the pass** (D2): the sphere raster also releases a bound renderable that no view listed for
   K prepares. **Recommended**: no; the owner's rule is the package's (every other visual follows it), and a pass that
   guesses breaks objects drawn in one view of several. A debug-mode warning instead: a bound object that left every
   view's list for 60 prepares and is not disposed is logged with its id.
3. **Public API**: none changed. **Recommended**: as stated.
4. **The spec files**: this slice writes `particle-store.md` (Resets) and `sphere-raster.md` (Kernels), the first of the
   areas' spec files. **Recommended**: yes.

## Testing strategy

- Quick: the paged object's update that resets (a changed target of a known id) leaves the old `renderObject`'s
  `state.disposed` true (`target-paged-dispose.test.ts`, beside `page-store.test.ts`).
- Dawn (medium): `webgpu-paged-reset.test.ts` in `packages/plugin/headless/src/_test/`, next to `webgpu-paged-cull.test.ts`:
  a spy on the device's `createBuffer` and each buffer's `destroy`, two slot lists drawn in turn, N = 3 cycles; the
  storage buffers alive after cycle 1 equal those after cycle 3.

## Stages and lanes

### Stage 0: designs

- The loop filled; the draft and this plan agreed at GATE 0.

### Stage 1

- **RELEASE** (`briefs/release.md`, strong): D1, the tests, the spec sections, D2 as Gate 0 answers it. GATE 1: the
  Dawn count green in the WebGPU job; the quick lane.

### Last stage

- FINALIZE (the loop's). No novice pass: nothing a person sees changes; the leak's count is the proof.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| storage buffers alive across resets | `webgpu-paged-reset.test.ts` (Dawn, medium) | 0 growth after the first open | 1 |

## Order and parallelism

One lane. Core's `slice-5` and ui's `slice-8` may run beside it (no shared file).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- An object dropped while another view still draws it: dropped means no view draws it (the representation's object is
  replaced), so disposed is right; the test covers two views if the canvas has them.
- The Dawn job only shows it: the quick test pins the rule so a WebGL-only run still guards it.

## Out of scope

The page store's other paths (slice-2, slice-3); a general audit of every pass's release (filed if the lane finds one).

## Briefs to write

RELEASE, written ([briefs/release.md](briefs/release.md)); re-read at GATE 0.

Gate 0 answered 2026-12-12 (the author: "start with the first slice", on the question "agree slice-1's Gate 0 as
recommended"): questions 1–4 as recommended. Re-planned 2026-12-12: D1 also gives the store's object a state of its
own (a copy of its first member's); read in the code at the gate, the object shared that member's state object
(`paged.ts:519`, `:817`), so marking it disposed would have marked the member and the next object made from it.

Re-planned 2026-12-12: closed without a fold-back (the author: "i think we can skip foldbacks for this run; this is
fairly routine stuff").
