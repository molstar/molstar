# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next

Pace (the author, 2026-11-26): 2–3 agents at once, two lanes and a short third (loop.md).

1. HOME and FIX (stage A) running; their reports: check, review, look, merge.
2. GATE 1 after both: the gate's checks on a quiet machine, the medium lane alone, the gaps and the author's open
   questions (a tool claiming canvas clicks; `scene.pick {node}`; streaming's in-flight abort), a report.
3. Stage B, wave 3: SCENE, MENU, SELECTION (the slicing plan's B, 2 row).

## In progress

Stage A merged: FORMS (`da83c50d4`), PUBLIC (`51980a6e8`), CMDS (`0bfc24a30`), ENGINE2 (`2b94d6366`), SHELL
(`90fe383a8`, citations `767de4dcf`). Running, each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- FIX stage A: merged (`28f25d29f`).
- HOME (fast): reported; review (fast) and the orchestrator's look: one fix round running (the wells' titles, Clear
  hidden until hover, the glass wordmark, Load a copy with other ids, tooltips, a folded well kept).

## Carried from slice-1

- `../slice-1/fixes.md` Open: settle with no frames (a hidden pane); the stories' phone layout; the base's two red
  checks (`tsc -b` in legend.tsx; `check:workspace` on unbuilt `lib/` exports) for the first FIX.
- `../slice-1/gaps.md` G-1 … G-12 (G-12: the minimal bound is full, +140.0 of +140: trim before any lane lands); `../slice-1/gate-2.md`'s deferred asks (G2-2, G2-3).
- `packages/struct/TODO.md`.

## Followups

- Every test run is filtered and excludes particle and Prism tests ([loop.md](loop.md)); lanes never run `git stash`
  (a shared stash was applied in a lane's worktree in slice-1).
- `check:workspace` at every merge: its import-graph rule caught what reviews missed.
- Dawn installed in `.cache/native`; native GL left to CI; `data/large/4v6x.bcif` by `scripts/fetch-large-fixtures.mjs`.

## Blockers and open questions

- None.
