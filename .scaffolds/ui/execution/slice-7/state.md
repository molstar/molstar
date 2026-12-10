# State: slice-7

**Where it stands**: **paused 2026-12-10 by the author** ("there is more that will need to be done"). GATE 0 answered
(all as recommended, no mocks). GATE 1's other half done: the three drafts folded into `shell.md` (D1, D3, D4, D6, D7,
D10) and `components.md` (C15–C27; C27 the U43 verification: a menu under a transformed root is placed on its anchor by
a body wrapper, not drawn at the root's scale); both designs `pending` in `designs-in-specs.json` until their lanes
write the spec leads. Briefs for every lane written (`briefs/`, with `common.md`). No code on this branch.

**Lanes**: none done, none merged. LINE, STAGE, STRIPS and COUNT were started in worktrees `ui7-<lane>` (branches
`ui7/<lane>` from `b0157e6c6`) and stopped at the pause:
- LINE, STAGE, STRIPS: no commits, worktrees clean.
- COUNT: one commit on `ui7/count` (`630cfe238`, `formatCount` in core's `util/number.ts`, its test, a new
  `packages/core/src/util/_spec/README.md`, a line in `packages/core/AGENTS.md`), unreviewed, not merged; its status
  line item half-done and uncommitted in that worktree.
TABS, TABLE, ZOOM, SMALL, TIMELINE, MOVE not started.

**Next**: on the author's word: review COUNT's commit (and its `packages/core/AGENTS.md` edit) before any merge; rerun
LINE, STAGE, STRIPS from their briefs; the rest in the plan's order. The lane worktrees can be removed if the work is
re-planned.

**Decided**: `formatCount` in core's `util/number.ts` (the coordinating session, 2026-12-10); export entries in
`packages/ui/package.json` for built modules allowed at a lane's merge (same).

**Sizes at the slice's start** (2026-12-10, this base): headless models 218.7 kB, commands alone 191.4 kB, shell view
274.1 kB, stage view 214.8 kB.
