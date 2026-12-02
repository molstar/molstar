# State: slice-8

Branch: `struct-viewer`   Head: see `git log`. Nothing pushed.

## Where it stands (morning summary, 2026-12-02)

The overnight loop ran every lane of the sort, plus three the author added or the work found: UI-3, V5-3, CLEAN-ROOM,
PLUGIN-FIXES, EXT-STORIES, MEMORY, DOCS-2, TESTS-3, EXT-FAIL — each reviewed fresh, fixed in a round, merged and
recorded (`findings.md`). The close's full run is green (`measurements/close.md`): the whole repo's quick lane 57 s,
medium 23 s, sizes and the perf tier within their bounds. The record: `records/slice-8/2026-12-02-slice-8.md`.

## Held (the author's word)

1. The PR to `master` and any push; the force push to `seq-dev/struct-viewer` (the purged images: "Not now").
2. EC-72: the row says focusing over several structures focuses one part with a warning; the code refuses it as
   `struct.target.ambiguous`. Which is right?
3. EC-147: an empty session name gives "session", the row says a name from the loaded entries. The row or the code?

## For the author's look

- The Beta badge (Home's heading, Help's line) and the docs' beta note.
- Scene's fixed split, a row's busy spinner (Density), a cut's "Show the plane", Home's section rows.
- The extensions' stories (`Struct*/Viewer/Extensions/…`), PDBe's and RCSB's Failed states.
- v5's restored params (Settings › device, trajectory direction and timing, the new keywords, BlobSurface and
  Polyhedron, Reset Axes).

## Open (no decision needed)

- `scene-inspector.test.ts` "a type from the strip…" fails alone and on the base (seed 722).
- The heap guard at its edge on the whole repo (638 of 640 MB).
- The native GL suite not measured under the memory cap; 9 edge cases built and untested.

Closed 2026-12-02: records/slice-8/2026-12-02-slice-8.md (pending the author's look and the held decisions).
