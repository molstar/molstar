# State: slice-7

**Where it stands**: at GATE 2 (2026-12-11). Every lane of stages 1–3 merged and reviewed, its findings fixed: LINE,
STAGE, STRIPS, COUNT, TABS, TABLE, ZOOM, SMALL, DOCK, TIMELINE, MOVE. The lane worktrees and branches removed. The
changelog entry `.v6/changelogs/ui-dense-composition.md`; the spec map gains tabs, table, zoom and history, nothing
pending.

**In progress**: nothing; GATE 2 waits on the authors' look.

**Next**: GATE 2 (the stories and Struct\*'s and Seq\*'s viewers, 1440 and 800, light and dark, pointer, keys and
touch); then FIXES, the novice pass, the measurements (a table's scroll, a drawing's pan, the line's fit as perf cases),
the last gate, FINALIZE.

**Blockers**: none.

**Decided**: `formatCount` in core's `util/number.ts`; `packages/ui/package.json` export entries for built modules are
the orchestrator's (the coordinating session, 2026-12-10/11); the authors' two answers (2026-12-11) as the re-plan says;
over and in place as drop targets opt-in by `placements.drop: 'stage'` (the default keeps the centre's Window); a size
bound raised with headroom where a lane needs room, its reason recorded (2026-12-11).

**Limits raised**: the stage view's bound 225 → 236 kB (`_measure/sizes.mjs`): the line's items by priority, its
subject, the middle cut and the marks layer took it to 224.8 kB.

**Sizes at the slice's start** (2026-12-10): headless models 218.7 kB, commands alone 191.4 kB, shell view 274.1 kB,
stage view 214.8 kB.
