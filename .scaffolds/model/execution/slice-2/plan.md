# Plan: slice-2

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-2`. What a volume server answers is plain data before it is a `Volume`: a block's grid and values by a
function (M2), the server's header and its URLs outside the plugin (M3) ([sources](../../sources/README.md)).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` (closed) | retargeted pages | a page whose targets alone changed kept by the next version |
| `slice-2` | a volume server's answers | a block's grid with no `Volume`; the header and the URLs |

## The designs

| Design | Lanes |
|---|---|
| none yet: `design/volume-server.md`, drafted by the lane and agreed before M3 | READERS |

## How this work runs

- **A lane is an area, not an item**: one agent holds the files its items share, takes them in the order below with a
  commit each, and is resumed for the area's next work while warm. Why: the items read the same code, and an agent an
  item would read it again each time.
- **At most three lanes at once** across the packages, wide runs one at a time (the loop's Measuring).
- The lane is reviewed whole, once, by a fresh agent; each new test is shown failing on the item's parent.
- **READERS** is the io scaffold's `slice-1` lane, its items here after the readers': the same data further on, the
  same consumers.

## Done when

- M2: a function gives a block's dimensions, axis order, cell, box and values; `volumeFromDensityServerData` is written
  on it, its volumes equal to today's (a test over the three axis orders).
- M3: the header's type and the URLs of a cell and of a box stand in this package; the plugin's streaming uses them, its
  own names kept as re-exports.
- `packages/model/_spec/formats.md` says both; the checks pass.

## Gate 0

1. **Public API, M2: `getDensityServerGrid(source)`** beside `volumeFromDensityServerData`
   (`formats/volume/density-server.ts`). **Recommended**: yes, additive.
2. **M3's home**: `@molstar/model`'s `formats/volume/` or `@molstar/io`. **Recommended**: model, beside the block's
   reading: the URLs are of a box in a cell, and io has neither.
3. **The sampling a detail level is answered at**: the server's limits are not in its header, so a client can only read
   the answer. **Recommended**: not here; a field of the header is the server's change, asked by itself.

## Testing strategy

- Quick: the grid function against the volume's; the URLs as strings; the plugin's streaming tests unchanged.

## Stages and lanes

### Stage 0

- The loop filled; this plan agreed at GATE 0.

### Stage 1

- **READERS** (the io scaffold's `slice-1`, its brief there): M2, M3. GATE 1: the workspace's quick lane.

### Last stage

- FINALIZE.

## Measurements

None.

## Order and parallelism

After the io items, by the same agent.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the package's
`TODO.md`, this work folder.

## Known risks

- The plugin's names are public: kept, so nothing breaks.

## Out of scope

The server.

## Briefs to write

None here: the io scaffold's READERS brief holds these items.

Re-planned 2026-12-14: one pull request for this work and its siblings in the other scaffolds (the author, 2026-12-14: "ok, i am thinking we leave STORE and "clip unions and handles" for later and we do rest in a
single PR?").

Gate 0 answered 2026-12-14. Gate 0 taken as recommended on every question, on the author's "ok" to starting with the recommended answers; each answer
stands for the author's review of the pull request, and a lane that finds one wrong says so in the findings and takes
the smaller change.
