# State: slice-2   (updated 2026-11-27, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

Gate 0 passed; stage A merged; GATE 1 answered. Stage B's first versions are all merged; the fix stage runs. Merged in it: SELECT-3, LEGENDS, LOOKS-3, TOOLBAR, FORMS-2, CLIPPING-2 (`db75b4936`).
Plugin minimal +145.2 of +147 kB (raised at SELECT-3); the app's start about 4,893,000 of 4,914,000.

## In progress

Two lanes at once (loop.md), each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- SEQ-BAND-2 (strong, a569838253b881236): in its fix round. The band stays on seqx (the author, 2026-11-27: "packages/sequences
  will be deleted. if we are missing any features in 'seqx', we will need to add them"): a gap in seqx is added there.
- SELECTION-ANY (strong, af691ecae5b5505c7): `briefs/selection-any.md`; item 0 the atom menu's Color (merged ahead).

## Next

Order (the author, 2026-11-27: "finish initial versions of these [VOLUME, PARTICLES, STATE-TREE, PLACES] and then
start fixing"):
1. The fix stage (PLACES-2 merged, `dc560d9e9`: the quick lane stable), two at a time, in the order of the orchestrator's walk
   (2026-11-27: load, recolor, select, color the selection; `fixes.md` › the walk), the core tasks first:
   - VOLUME-2 at the next free slot (bugs first: the level rows' value, streamed density's histogram, scrubbing);
   - PROGRESS (fast: a download's pill shows its progress);
   - CLIPPING-3 after them (the representations field: Through's chips, All and None);
   - SEQ-BAND-2 with HIST-LOG-2; then SCENE-OTHER; then `fixes.md`'s remaining Open.
3. After the fix stage, the layout check leaves the merge checks and runs by hand at gates (loop.md › Checks).
4. G1-6 (the heavy lane and the perf tier at a quiet moment), GATE 2, NOVICE, MEASURE, GATE 3, FINALIZE.

Agents (reuse only while warm): CLIPPING-2 a9d79df1f92851548, FORMS-2 a8dc104d2231c3d72, TOOLBAR a94a924f9304d1bd8, LOOKS-3 a7cdd4fe6bf05b647, SELECT-3 a7619704bfce52ec4, LEGENDS a3d4dc21bd9da820c, PLACES a257e36f2fbe7ff89, STATE-TREE a50a1a2c41cd5faa9, PARTICLES a4749ae01020e0a19, EXPORT a5a2f6b8c865635d3, VOLUME aafdc068fa71ef980, SEQ-BAND a1486c6866ea5030c, SNAPSHOTS a741a4ed7bc824355,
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
