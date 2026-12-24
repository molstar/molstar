# Plan: slice-1

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-1`. Two readers give what their files say: a mode 6 map is read (I1), a map whose reads are deferred is
returned with its values (I2), and the annotation reader gives instance points and counts the lines it passes over
(I3) ([sources](../../sources/README.md)). No draft: each is a correction within an agreed design, amended in the
lane.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` | readers that say it all | mode 6, deferred reads, instance points, unread lines |
| the next | chunked arrays | a Zarr and OME-Zarr reader and its codecs (I4), its sources read and a draft first |

## The designs

| Design | Lanes |
|---|---|
| [volume-maps](../../design/volume-maps.md) | READERS |
| [annotation-lines](../../design/annotation-lines.md) | READERS |

## How this work runs

- **A lane is an area, not an item**: one agent holds the files its items share, takes them in the order below with a
  commit each, and is resumed for the area's next work while warm. Why: the items read the same code, and an agent an
  item would read it again each time.
- **At most three lanes at once** across the packages, wide runs one at a time (the loop's Measuring).
- The lane is reviewed whole, once, by a fresh agent; each new test is shown failing on the item's parent.
- **READERS is one lane over three packages**: this work, the model scaffold's `slice-2` (the density server's grid and
  addressing) and core's C8 (a download's error). Why one: each is bytes becoming plain data, with the same consumers
  (model's formats, the volume server, the plugin's streaming) to check.

## Done when

- I1: a mode 6 map reads as a `Uint16Array`, both byte orders (an io test), and `volumeFromCcp4` makes a volume of it (a
  model test); `servers/volume`'s packer takes it or refuses it by name; modes 3, 4, 16 and an unknown one still
  refused, each by its own message.
- I2: `parseFile` over a handle whose reads are deferred returns the values; a read that fails is a
  `ReaderResult.Error`.
- I3: an `instancePoint` line is a record with its instance's id; a file of other types gives its records and how many
  lines were not read; the particle list's builder unchanged for `point` and `orientedPoint`.
- The designs and `_spec/README.md` (Readers: the contract) say it; the checks pass.

## Gate 0

1. **Public API, I3: `CryoEtDataPortalNdjsonRecord` gains `InstancePoint`** (`type: 'instancePoint'`, `location`,
   `instance_id`). **Recommended**: yes. It widens a union: a consumer that tells the two types apart by exclusion reads
   the third as the other, so model's builder is the lane's to check. Field names confirmed against the portal's
   documentation first.
2. **Public API, I3: `CryoEtDataPortalNdjsonFile.unread`**, a count by type (`ReadonlyMap<string, number>`), or the
   `ReaderResult`'s warnings. **Recommended**: the warnings, which every reader has: no field added.
3. **I1 in `servers/volume`**: packed as it is, or as floats. **Recommended**: the lane reads whether the pack format
   has the type; where it has not, floats, said.

## Testing strategy

- Quick, bytes made in the test: `reader/_test/ccp4.test.ts`, `reader/_test/cryoet-ndjson.test.ts`; model's
  `formats/volume/` and `formats/particles/` tests for the consumers.

## Stages and lanes

### Stage 0

- The loop filled; this plan agreed at GATE 0.

### Stage 1

- **READERS** (`briefs/readers.md`, strong): I1, I2, I3, then model's M2 and M3, then core's C8. GATE 1: the
  workspace's quick lane.

### Last stage

- FINALIZE.

## Measurements

None: no path's cost changes.

## Order and parallelism

READERS beside any lane of the other packages' works: no file shared.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the package's
`TODO.md`, this work folder.

## Known risks

- I1 opens a path to consumers that never saw the type: each reader of `getCcp4ValueType` is found by a search.

## Out of scope

Mode 12 and mode 101 maps; the Zarr reader.

## Briefs to write

READERS, after GATE 0.

Re-planned 2026-12-14: one pull request for this work and its siblings in the other scaffolds (the author, 2026-12-14: "ok, i am thinking we leave STORE and "clip unions and handles" for later and we do rest in a
single PR?"). I4, the
Zarr reader, joins this work as its Stage 2, by READERS resumed: its sources read and a draft first, agreed by the
author with the codecs' dependencies (a question of its own) before any code.

Gate 0 answered 2026-12-14. Gate 0 taken as recommended on every question, on the author's "ok" to starting with the recommended answers; each answer
stands for the author's review of the pull request, and a lane that finds one wrong says so in the findings and takes
the smaller change.

Re-planned 2026-12-14: no Stage 2; the Zarr reader (I4) is left out of this work, on the author's question whether it
belongs here yet. Why: nothing in the shared packages reads Zarr; its one dependency (a Zstandard decoder in
JavaScript, where the platform has none) would come with every install; and a codec is not settled before its frames are
checked against the reference library's. It joins when a reader in this repository needs it.
