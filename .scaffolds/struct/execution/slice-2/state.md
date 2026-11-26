# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next

1. CMDS: its fix round's report, then check, merge (it merges `struct-viewer` in first).
2. SHELL and ENGINE2's reports. HOME after SHELL (it draws into the viewer SHELL creates); its brief then.

## In progress

Started 2026-11-26, each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- SHELL (strong), ENGINE2 (strong): started 2026-11-26 (wave 2; the viewer and app skeletons at `36354b055`).
- CMDS (strong): reported (6 commits); the orchestrator's checks green (tsc, storybook tsc, lint, format, 921 struct
  tests; minimal +140.0, PUBLIC's trim makes room); its review (strong) running. To the author: a tool claiming canvas
  clicks needs a core mechanism (`tool.set`), so the measure tool takes picks by command only; `scene.pick {node}` in
  five mocks means the tree's row.
- PUBLIC: merged (`51980a6e8`); worktree removed. Minimal +128.6 of +140 kB.
- FORMS: merged (`da83c50d4`); worktree removed. Correction: the base's `tsc -b` red was stale incremental build info
  (`fixes.md` amended); `check:workspace`'s unbuilt-`lib/` CSS line stays for the first FIX.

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
