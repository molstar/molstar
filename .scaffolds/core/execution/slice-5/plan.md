# Plan: slice-5

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item (slice-4's
loop as it stands, its fold-back applied); the items are [checklist.md](checklist.md).

Work id `slice-5`. Three needs of `@molstar/core` outside `repr`, found where `@molstar/graphics` and its hosts draw
large scenes (the graphics scaffold's sources, C1, C2, G8, restated here as core's): a fast bounding sphere beside
`BoundaryHelper` (C1), bytes recognised across realms (C2), and the input observer's wheel and pinch (G8: the event's
modifiers, a pixel delta's size, a pinch's centre in element pixels). Each a general improvement with its own tests.
Core's other areas join the scaffold's checks for this work (manifest, the checks' scope): `util/input/`,
`util/type-helpers.ts`, `math/geometry/`. One draft, [drafts/outside-repr.md](drafts/outside-repr.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-4` (closed) | `repr` | values, definitions, heads, writing at scale |
| `slice-5` | outside `repr` | a Ritter sphere; bytes across realms; the wheel's modifiers and pixels, the pinch's centre |

## The designs

| Design | Lanes |
|---|---|
| none yet: the draft's sections become `design/bounds.md` and `design/input.md` at GATE 0 | SPHERE, BYTES, INPUT |

## How this work runs

- The loop's rules as slice-4 left them (item 8 of the guide); every merge runs the whole workspace's quick lane.
- Three lanes at once; no file shared.

## Done when

- SPHERE: a `'ritter'` mode of `BoundaryHelper` (question 1), the same two passes (include, `finishedIncludeStep`,
  radius) its callers make today, radii included; its sphere contains every point
  (a seeded property test over box, slab and ball clouds and degenerate ones: one point, collinear, duplicates); its
  radius within 20 % of `BoundaryHelper`'s on the same clouds; a heavy `itWithin` at 100 k positions.
- BYTES: `ReadonlyUint8Array.is` true for a `Uint8Array` of another realm (a jsdom test and a `vm` context in Node),
  false for other typed arrays and strings; the CIF parser reads bytes from another realm as bytes (an `@molstar/io`
  test).
- INPUT: the wheel's modifiers from the event; a pixel delta's size in an additive `pixelSpinX`/`pixelSpinY`; the pinch's centre in element
  pixels; jsdom tests for each; every composer of `WheelInput` and `PinchInput` found and unchanged in behaviour unless
  the answer says otherwise.
- The checks pass: the repository's and the instance's; the manifest's checks' scope line updated.

## Gate 0

1. **Public API, C1: a new export `Sphere3D.fromPositionsRitter(out, data: PositionData)`** in
   `math/geometry/primitives/sphere3d.ts`, beside `computeBounding` (centroid and farthest point: looser) and
   `BoundaryHelper` (tighter, slower). **Recommended**: yes; `getBoundary` not changed (a later choice by measurement).
   Alternative name: `Sphere3D.computeRitter`.
2. **C2's test**: `Object.prototype.toString.call(x) === '[object Uint8Array]'` (true across realms, one call).
   **Recommended**: yes; no API change.
3. **G8, the modifiers**: `onMouseWheel` reads `ctrlKey`, `metaKey`, `shiftKey`, `altKey` from the wheel event (a
   trackpad pinch arrives as Ctrl+wheel with no key event). **Recommended**: yes, a fix; a binding on Ctrl+wheel then
   matches a pinch, which is what the event says.
4. **Public API, G8, pixel deltas**: `normalizeWheel` keeps `spinX/Y` as today for line and legacy events, and for a
   pixel delta with no legacy `wheelDelta` sets the spin to `delta / 100` (a notch's pixels in the browsers that send
   both) instead of ±1. **Recommended**: yes, documented in `.v6/plans/breaking-v6-changes.md` (a trackpad's zoom per
   event changes). Alternative: the spin kept, a new field `pixelSpin` the trackball reads (additive, every other reader
   unchanged).
5. **Public API, G8, the pinch's centre**: `PinchInput` gains `centerX`, `centerY` (element pixels, as `x`, `y` are
   elsewhere), the page fields kept. **Recommended**: yes, additive.

## Testing strategy

- SPHERE: seeded property tests (containment, the bound against the helper), quick; the rate heavy.
- BYTES: jsdom and `vm` realms, quick.
- INPUT: jsdom, a wheel with `ctrlKey`, pixel deltas of 4 and 100 px with and without `wheelDelta`, a two-touch pinch on
  an offset element.

## Stages and lanes

### Stage 0

- The loop filled; the draft and this plan agreed at GATE 0; the draft's sections into `design/`.

### Stage 1

- **SPHERE** (`briefs/sphere.md`, fast), **BYTES** (`briefs/bytes.md`, fast), **INPUT** (`briefs/input.md`, strong), at
  once. GATE 1: all merged; the wheel and pinch tried by hand (mouse, trackpad, touch) in the struct viewer.

### Last stage

- FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a Ritter sphere of 100 k positions | `boundary-helper-ritter.test.ts` (heavy `itWithin`) | under 2 ms | 1 |

## Order and parallelism

Three lanes at once. The graphics scaffold's `slice-4` ZOOM gains from INPUT when both land; neither waits.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`,
`packages/core/TODO.md`, this work folder, `.scaffolds/core/_checks/*.json`.

## Known risks

- INPUT changes every app's wheel: the composers of `WheelInput` (the trackball, the struct viewer's, Seq\*'s) found by a
  search, each case tried at GATE 1.

## Out of scope

`getBoundary`'s choice of method (a later measurement); the trackball's zoom about the pointer (graphics' slice-4).

## Briefs to write

SPHERE, BYTES, INPUT written; re-read at GATE 0.

Gate 0, question 1 answered 2026-12-12 (the author: "instead of this, maybe add another option to \"boundary helper\""):
Ritter's sphere is a mode of `BoundaryHelper` (`new BoundaryHelper('ritter')`, beside `'6' | '14' | '26' | '98'`), not
a `Sphere3D` function; no new export, `EposQuality` widened. The other questions open.

Gate 0, question 4 answered 2026-12-12 (the author: "here maybe i would go with the additive field?", on the spin
becoming `delta / 100` as a v6 break or an additive `pixelSpin`): additive. `normalizeWheel`'s `spinX`/`spinY` unchanged
(every reader as today); `WheelInput` gains `pixelSpinX`/`pixelSpinY`, a pixel delta's spin at its size
(`delta / 100`; line, page and legacy events as their spin); no break, nothing in `breaking-v6-changes.md`. The
trackball's zoom reads it in graphics' slice-4 where it lands.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 as recommended, questions 2, 3 and 5 (1 and 4 answered before), the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.

Re-planned 2026-12-13 (the author: "ok, add separate optional \"is pinch\" flag makes most sense"): I1 built as an
optional `WheelInput.isPinch` (a wheel with `ctrlKey` while no Control key is held), `modifiers` left the held keys;
the event's modifiers in `modifiers` and a Ctrl binding of the zoom not taken (a pinch would match no zoom binding).
