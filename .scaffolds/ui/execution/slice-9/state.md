# State: slice-9   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates-2026-12-14`   Head: `80a1d5b69` and the state's commits

## Where it stands

Stage 1 built, reviewed and merged on the integration branch; Stage 2 agreed, its build not started.

## In progress

PARTS's first stage is merged (`482c92183`): quick tests of ui, struct and seq (11129) and the stories' type check pass on the
branch. The stage's draft was reviewed by a fresh agent and
changed for it (what a press and a claim are, idle by the keyboard, the chip's place).

- 2026-12-15: the stage (`briefs/stage.md`, N40–N45) merged with its review's fix round; the package's exports for the
  card, the block and the pane label added at the merge. Checks: tsc, check:workspace, lint, format, quick ui/struct/seq
  11169 passed. Not driven: linked panes moving together (the demo's canvases do not move). Followup, older than this:
  in a split the first pane fills to the area's edges and the others are inset by 4 to 6 px.
## Owners

None.

## Next

1. The integration branch's final checks; the stage in the Struct\* app by eye.

## Blockers and open questions

None of the author's. Not driven: the linked panes moving together.

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
