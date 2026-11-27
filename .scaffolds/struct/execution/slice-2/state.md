# State: slice-2   (updated 2026-11-27, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

Gate 0 passed; stage A merged; GATE 1 answered. Stage B's first versions are merged up to VOLUME (`f3966d5c5`), then ORDER-FIX-3: the quick lane green. Plugin
minimal +144.4 of +145 kB; the app's start budget 4,910,000 (4,899,712 at VOLUME's merge).

## In progress

Two lanes at once (loop.md), each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- PARTICLES (strong, a4749ae01020e0a19): `briefs/particles.md`.
- EXPORT-2 reported (a5a2f6b8c865635d3); its review found two medium bugs (a quiet run's `finally` clears a person's
  queue; a quiet run counted by `queue: 'refuse'`), a stale `mode`, `export-model.ts` past 800, dated quotes in the
  spec, the viewport break unrecorded. Its fix round running on its agent.

## Next

Order (the author, 2026-11-27: "finish initial versions of these [VOLUME, PARTICLES, STATE-TREE, PLACES] and then
start fixing"):
1. EXPORT-2's look and merge; STATE-TREE and PLACES (no briefs yet: views.md › State tree and
   Extensions' places; the slicing rows).
2. The fix stage, in an order set by the orchestrator's walk of the core tasks in `apps/struct-viewer`: SELECT-3,
   CLIPPING-2, SEQ-BAND-2, TOOLBAR, LOOKS-3, HIST-LOG-2, FORMS-2, LEGENDS, and `fixes.md`'s Open.
3. After the fix stage, the layout check leaves the merge checks and runs by hand at gates (loop.md › Checks).
4. G1-6 (the heavy lane and the perf tier at a quiet moment), GATE 2, NOVICE, MEASURE, GATE 3, FINALIZE.

Agents (reuse only while warm): VOLUME aafdc068fa71ef980, SEQ-BAND a1486c6866ea5030c, SNAPSHOTS a741a4ed7bc824355,
HELP abc081ff21a8dc22b, layout rules a5602eac5d42b8630, HIST-LOG a6abddaa646f6505a, SUPERPOSE a01aa23c267cb3f31.

## Carried from slice-1

- `../slice-1/fixes.md` Open; `../slice-1/gaps.md` G-1 … G-12; `../slice-1/gate-2.md`'s deferred asks (G2-2, G2-3).
- `packages/struct/TODO.md`.

## Followups

- Every test run is filtered and excludes particle and Prism tests ([loop.md](loop.md)); lanes never run `git stash`.
- `check:workspace` at every merge: its import-graph rule caught what reviews missed.
- Native GL left to CI: VOLUME's `transfer-function-gl.test.ts` (medium) is unverified until CI runs it.
- `features.md` F-EXPORT-9 (viewport save and load) to mark dropped from the view at EXPORT-2's merge.

## Blockers and open questions

- None.
