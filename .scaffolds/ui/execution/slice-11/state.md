# State: slice-11   (updated 2026-12-19, by the lane)

Branch: `ui-updates-2026-12-19`

## Where it stands

Built: N59 (`4cc504f9a`), its quick test shown failing without it (4 of 4 cases red on its parent's code), stage §3.4,
the story `Stage/Stage › PaintStroke`. Drafted and mocked, at Gate 1: N60 ([drafts/beside-fit.md](drafts/beside-fit.md),
`Design/Mocks › Beside Fit`) and N58 ([drafts/head-alone.md](drafts/head-alone.md), `Design/Mocks › Head Alone`).

## Findings

- The crowded rule folds a column by a rest of its head (`by: 'part'`, `crowded.ts`), told apart from an app's rest only
  by the set it remembers: a rest made the group's own needs the shell's fold to say it is the shell's (N58's H3,
  `by: 'shell'`).
- A part's rest is saved with the layout (only the crowded rule's is opened before a save): N58 changes what a stored
  rested head opens as.
- Coalesced samples are the browser's: the story shows them by hand only (a synthetic drag has none).

## Next

Gate 1: the author plays the two mocks and answers the drafts' questions; agreed, each goes into `design/shell.md` and
its items into the checklist.

## Blockers and open questions

The drafts' questions (N60: 4, N58: 3).

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
