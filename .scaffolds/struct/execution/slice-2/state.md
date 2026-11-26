# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next


Pace (the author, 2026-11-26): 1 lane at a time once FOCUS and QA-LAYOUT finish (loop.md).

1. The quality pass (the author, 2026-11-26): LOOKS, LAYERS and QA-FIDELITY merged; QA-LAYOUT running, FOCUS (SCENE's agent) beside it; new feature lanes wait. After, one at a time, each to its owner (loop.md › Lanes reuse
   their owner's context): EXPORT first (the author: Prism's Export tab, all its options) to LOOKS (the canvas card,
   the image) ; CLIPPING (with the tool chip) then MOVE to SELECTION; SUPERPOSE to LAYERS; SINGLE to
   SHELL; HIST-LOG to CMDS; SETTINGS to LOOKS. Agent ids: SCENE ac83607beb11e1b09, SELECTION a0e6d6200f19f508b,
   LAYERS a2f0d4bf14e637c63, SHELL a7a4418ff128ea5e7, CMDS a917ecb8e6270fc42, LOOKS a880d1bdcdf5708b8.
2. Then HELP and SNAPSHOTS (with G1-7's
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
