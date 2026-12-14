# Plan: slice-6

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-6`. Geometry several packages need and none shares: keyed draws (C3), a grid of spheres that takes
inserts (C4), polylines simplified and resampled (C5), a ray against a mesh (C6) and on a distance grid (C7); and a
download no server answered told by its error (C8) ([sources](../../sources/README.md)). Each is pure, typed-array
code with its own tests.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-4` (closed) | `repr` | values, definitions, heads, writing at scale |
| `slice-5` | outside `repr` | a Ritter sphere; bytes across realms; the wheel and the pinch |
| `slice-6` | geometry to share | keyed draws, a sphere grid, polylines, two rays; an error for no answer |

## The designs

| Design | Lanes |
|---|---|
| none yet: `design/geometry.md`, the signatures as types, drafted by MATH and agreed at GATE 0 | MATH |

## How this work runs

- **A lane is an area, not an item**: one agent holds the files its items share, takes them in the order below with a
  commit each, and is resumed for the area's next work while warm. Why: the items read the same code, and an agent an
  item would read it again each time.
- **At most three lanes at once** across the packages, wide runs one at a time (the loop's Measuring).
- The lane is reviewed whole, once, by a fresh agent; each new test is shown failing on the item's parent.
- **MATH is one lane**: C3 to C7 share the conventions of `math/geometry` (typed arrays, an `out` first, no allocation
  in a query) and one way to test (a brute-force oracle over seeded cases).
- **C8 is READERS'** (the io scaffold's `slice-1` lane): it is the loading path's, not geometry's.

## Done when

- C3: the draw of a key is the same in any order and equals `pcgHash`'s by definition; a mean and a spread test; the
  quaternions of unit length and uniform (Shoemake's method).
- C4: `overlaps` equals a brute-force pass over random inserts, radii mixed and gaps included; a query allocates
  nothing.
- C5: no point farther than the tolerance from the simplified line; the resampled points equally spaced by arc length,
  the ends kept; a line of one point and of repeated points.
- C6: the nearest hit equals a pass over every triangle, through a lookup and without; a ray on an edge, a degenerate
  triangle.
- C7: the hit on a sampled sphere and box within a cell's tolerance, the gradient's direction; a ray that misses, one
  that starts inside.
- C8: a rejected `fetch` (no abort) throws the named error with its `source` and its cause; an abort as today.
- Core's `_spec/` says the rules; the checks pass.

## Gate 0

1. **Public API, new exports**: `keyedUniform` and `Quat.fromKeyedUniform` (C3), `SphereGrid` in `lookup3d/` (C4),
   `polyline.ts` (C5), `mesh-ray.ts` (C6), `distance-field-ray.ts` (C7). **Recommended**: yes, all additive; the names
   settled in the draft.
2. **C6 and C7 last, and cuttable**: no code in this repository calls them yet. **Recommended**: built last, cut where
   the lane's time runs out.
3. **C8's name**: `NetworkError` (`code: 'network'`), beside `HttpStatusError`. **Recommended**: yes; the message kept as
   it is.

## Testing strategy

- Quick: seeded properties against an oracle, small. Heavy: `itWithin` for C4's and C6's queries at 100 k items.

## Stages and lanes

### Stage 0

- The loop filled; the signatures' draft; GATE 0.

### Stage 1

- **MATH** (`briefs/math.md`, strong): C3, C4, C5, then C6, C7.
- C8 by READERS.
- GATE 1: the workspace's quick lane.

### Last stage

- FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| an overlap query, a ray's query, at 100 k items | the heavy cases | set from the first measured run, with headroom | 1 |

## Order and parallelism

MATH shares no file with any other lane; it waits only for a free place among the three.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the package's
`TODO.md`, this work folder.

## Known risks

- A shared routine nobody adopts: each names, in its draft, the code in this repository that would call it, or says
  none.

## Out of scope

C9 and C10: their shapes are open.

## Briefs to write

MATH, after GATE 0.

Re-planned 2026-12-14: one pull request for this work and its siblings in the other scaffolds (the author, 2026-12-14: "ok, i am thinking we leave STORE and "clip unions and handles" for later and we do rest in a
single PR?"). The signatures'
draft is MATH's first item, reviewed with its code: every export is additive.

Gate 0 answered 2026-12-14. Gate 0 taken as recommended on every question, on the author's "ok" to starting with the recommended answers; each answer
stands for the author's review of the pull request, and a lane that finds one wrong says so in the findings and takes
the smaller change.
