# State: slice-2   (updated 2026-11-27, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

Gate 0 passed; stage A merged; GATE 1 answered. Stage B's first versions are all merged: VOLUME, PARTICLES, STATE-TREE, PLACES (`f00e10f4d`).
Plugin minimal +144.8 of +145 kB; the app's start 4,882,379 of 4,914,000.

## In progress

Two lanes at once (loop.md), each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- PLACES-2 (PLACES' agent): since PLACES' merge the quick lane fails one test a run (`frames-view`, `move-view`),
  likely the lazy Selection panel; fixed at its cause before the fix stage.

## Next

Order (the author, 2026-11-27: "finish initial versions of these [VOLUME, PARTICLES, STATE-TREE, PLACES] and then
start fixing"):
1. PLACES-2 first (a stable quick lane), then the fix stage, two at a time, in the order of the orchestrator's walk
   (2026-11-27: load, recolor, select, color the selection; `fixes.md` › the walk), the core tasks first:
   - SELECT-3 (additive toggle, the mark's contrast, the picker's swatches, the status words) with LEGENDS;
   - TOOLBAR (Esc clears the focus and the selection, Clear focus, Expand, More's icon, the load's dim) with LOOKS-3;
   - CLIPPING-2 with FORMS-2 (segmented controls, wrapping strips and swatch rows);
   - SEQ-BAND-2 with HIST-LOG-2; then SCENE-OTHER; then `fixes.md`'s remaining Open.
3. After the fix stage, the layout check leaves the merge checks and runs by hand at gates (loop.md › Checks).
4. G1-6 (the heavy lane and the perf tier at a quiet moment), GATE 2, NOVICE, MEASURE, GATE 3, FINALIZE.

Agents (reuse only while warm): PLACES a257e36f2fbe7ff89, STATE-TREE a50a1a2c41cd5faa9, PARTICLES a4749ae01020e0a19, EXPORT a5a2f6b8c865635d3, VOLUME aafdc068fa71ef980, SEQ-BAND a1486c6866ea5030c, SNAPSHOTS a741a4ed7bc824355,
HELP abc081ff21a8dc22b, layout rules a5602eac5d42b8630, HIST-LOG a6abddaa646f6505a, SUPERPOSE a01aa23c267cb3f31.

## Carried from slice-1

- `../slice-1/fixes.md` Open; `../slice-1/gaps.md` G-1 … G-12; `../slice-1/gate-2.md`'s deferred asks (G2-2, G2-3).
- `packages/struct/TODO.md`.

## Followups

- Every test run is filtered and excludes particle and Prism tests ([loop.md](loop.md)); lanes never run `git stash`.
- `check:workspace` at every merge: its import-graph rule caught what reviews missed.
- Native GL left to CI: VOLUME's `transfer-function-gl.test.ts` (medium) is unverified until CI runs it.

## Blockers and open questions

- None.
