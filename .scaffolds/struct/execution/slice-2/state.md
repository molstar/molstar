# State: slice-2   (updated 2026-11-26, by slice-2's orchestrator)

Branch: `struct-viewer`

## Where it stands

**Gate 0 passed** (the author, 2026-11-26: "As recommended"; plan.md's Re-plan line). Wave 1 running. The base's
red checks (`fixes.md`) were green at `85caf75a2` with `lib/` built.

## Next


Pace (the author, 2026-11-26): 2 lanes at once again (the limit reset; loop.md).

1. The quality pass (the author, 2026-11-26): LOOKS, LAYERS and QA-FIDELITY merged; FOCUS and QA-LAYOUT merged: the quality pass is done. CLIPPING, INTERACT and EXPORT merged; SELECTION-2 merged; SETTINGS merged (73c189a26), LOOKS-2 next on its agent (running, with item 0 from the orchestrator's look); MOVE merged (with MOVE-2 from the orchestrator's look and MOVE-3 for the layout gate); the MOVE fix agent (a176cbbe5e3a7dbfc) owns move now. HOME-2 merged (b539eeabe; its agent aac2da3d8e7933a8d owns Home now). SCENE-2 merged (43b8f3790; its agent a6e322e849fce5e20 owns Scene now). SUPERPOSE running (a fresh fast agent, a01aa23c267cb3f31: LAYERS' cold). LOOKS-2 merged (8f164ff48). SINGLE merged (a7dcb03ba981c25b0 owns it). SUPERPOSE merged (d584d5fad; a01aa23c267cb3f31 owns it); SUPERPOSE-2 (its look) at the next free slot. HIST-LOG merged (b510cc97a; a6abddaa646f6505a owns it). App start budget 4.88 MB. SUPERPOSE-2 merged (9b6da34b2; a5602eac5d42b8630 owns the layout rules). ORDER-FIX-2 merged: three full shuffled runs green. HELP merged (f1c12286a; abc081ff21a8dc22b owns it). SNAPSHOTS merged (fa8e9e239; a741a4ed7bc824355 owns it). SEQ-BAND merged (f61b596fb; a1486c6866ea5030c owns it). VOLUME in its fix round (aafdc068fa71ef980); EXPORT-2 running (a5a2f6b8c865635d3). App start budget 4.91 MB. Order (the author, 2026-11-27: "finish initial versions of these [VOLUME, PARTICLES, STATE-TREE, PLACES] and then start fixing"): EXPORT-2 and VOLUME's fix round finish; ORDER-FIX-3 at the first free slot (a test red on struct-viewer); then PARTICLES, STATE-TREE, PLACES; then the fix stage (SELECT-3, CLIPPING-2, SEQ-BAND-2, TOOLBAR, LOOKS-3, HIST-LOG-2, FORMS-2, LEGENDS) in an order set by the orchestrator's walk of the core tasks in apps/struct-viewer. Plugin minimal +144.4 of +145. The app's start budget 4.86 MB (raised 2026-11-27, HOME-2 on SETTINGS). Next, two at a time, bugs first then owners back to back: INTERACT (HOVER's agent) then HOME-2
   (QA-FIDELITY's agent, ade50585325789372) at the first free slots; then SETTINGS (with the canvas settings' search) and LOOKS-2 after EXPORT on LOOKS' agent; SELECTION-2 then
   MOVE after CLIPPING on SELECTION's agent; SCENE-2 (SCENE's agent); SUPERPOSE (LAYERS); SINGLE (SHELL); HIST-LOG (CMDS).
   HOVER's agent: aa966fd54284e880b. Agent ids (last active, 2026-11-26; reuse only while warm): SCENE ac83607beb11e1b09, SELECTION a0e6d6200f19f508b (warm: CLIPPING just done),
   LAYERS a2f0d4bf14e637c63, SHELL a7a4418ff128ea5e7, CMDS a917ecb8e6270fc42, LOOKS a880d1bdcdf5708b8.
2. Then HELP and SNAPSHOTS (with G1-7's
   `models.session.summary`); SEQ-BAND; VOLUME and PARTICLES; STATE-TREE and PLACES; GATE 2.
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
