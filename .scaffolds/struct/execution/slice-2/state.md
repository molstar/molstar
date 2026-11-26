# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next


Pace (the author, 2026-11-26): 2 lanes at once, a review the short third (loop.md). Resumed after a pause.

1. HOVER merged; LOOKS in a second short round (the orchestrator's look); LAYERS running. Next when a slot frees:
   FOCUS (the author: Focus a Scene group), CLIPPING and SUPERPOSE after LAYERS (the Selection panel; each its own
   section file, so they can run together), then HIST-LOG and SETTINGS. Then HIST-LOG and SETTINGS (the author's look: v5's load actions and structure controls in full, the
   panel header as one pattern). SCENE merged (`61aa8fbfb`).
2. Then SELECTION (with G1-1's `tool.set`) and LOOKS; HIST-LOG and SETTINGS; HELP and SNAPSHOTS (with G1-7's
   `models.session.summary`); EXPORT and SEQ-BAND; VOLUME and PARTICLES; STATE-TREE and PLACES; GATE 2.
3. G1-6: the heavy lane and the perf tier alone at a quiet moment (load under 3), before GATE 2. G1-8: stage B's FIX.

## In progress

Stage A merged and GATE 1 answered (G1-5 to `@molstar/ui`, the rest as recommended). Running, each in
`.claude/worktrees/<lane>` on `struct/<lane>`: MENU (strong), started 2026-11-26; SCENE (strong) in its fix round
(review and look: the picked row moved to the viewer's model, decided by the orchestrator: navigation is the app's;
a drag one undo step; the quick section following the type; status sentences; touch-visible row actions).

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
