# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next

1. SHELL: integrating (merging `struct-viewer`, the canvas-host commit); then its review (strong), the orchestrator's
   look in a visible pane (the app at `?pdb=1cbs`, light and dark, desktop and phone), merge with the root `lint`
   script line (`node packages/struct/viewer/_lint/visual-language.mjs`); the viewer's size bound from its first
   measurement (+117 kB gz over plugin-default; bound about +130).
2. HOME after SHELL's merge (`briefs/home.md` written). Then FIX (stage A's: `fixes.md`'s open items) and GATE 1.

## In progress

Started 2026-11-26, each in `.claude/worktrees/<lane>` on `struct/<lane>`:
- SHELL (strong): reported; its dependencies applied (`ccfdefe30`); integrating its canvas-host commit.
- CMDS: merged (`0bfc24a30`); worktree removed. Minimal +129.7 of +140 kB. Open for the author: `tool.set` for
  a tool claiming canvas clicks (recommended: SELECTION); `scene.pick {node}` in five mocks (recommended: SCENE's own command).
- ENGINE2: merged (`2b94d6366`); worktree removed. For the author: streaming's in-flight abort via off and undo
  (a third engine change; the TODO).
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
