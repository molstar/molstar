# State: slice-9   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates-2026-12-14`   Head: `80a1d5b69` and the state's commits

## Where it stands

Stage 1 built, reviewed and merged on the integration branch; Stage 2 agreed, its build not started.

## In progress

PARTS's first stage is merged (`482c92183`): quick tests of ui, struct and seq (11129) and the stories' type check pass on the
branch. The stage's draft was reviewed by a fresh agent and
changed for it (what a press and a claim are, idle by the keyboard, the chip's place).

- 2026-12-15: PARTS built `briefs/stage.md` (N40–N45), six commits on `shared/parts`; a fresh agent's review found nothing
  serious (idle wired and allocating where the app never lets it idle, a view kept by the model, a lost release holding
  the guard, two tests that may pass for nothing); its fix round is under way. Nothing
  of it is merged. Looked at here from its own Storybook (port 6008): the card under the line on one edge, one radius and
  shadow; four pane labels 8, 8 from their corners and 36 high, light and dark. At the merge: `packages/ui`'s manifest
  exports `./stage/stage-card`, `./stage/stage-block`, `./shell/pane-label`. Followup, older than this: in a split the
  first pane fills to the area's edges and the others are inset by 4 to 6 px.

## Owners

None yet.

## Next

1. PARTS' report: its checks run here, its look against the mocks, its review, the merge.

## Blockers and open questions

None of the author's. Not driven in the mocks, so the build drives them: Space's pan, Escape in mid drag, the strip's
scroll past its ends, the linked panes.

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
