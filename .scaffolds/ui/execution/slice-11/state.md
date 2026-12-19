# State: slice-11   (updated 2026-12-19, by the lane)

Branch: `ui-updates-2026-12-19`

## Where it stands

Built: N59 (`4cc504f9a`), N58 (`e25e4a989`), N60 (`d8f7670bd`), each with a quick test shown failing without it
(N59 4 of 4, N58 3 of 4 before the person's-fold case was added, N60 3 of 3, by file copies of the parent's sources).
Gate 1 taken as recommended; the drafts folded into `design/shell.md` D1 and D2; the mocks deleted.

## Findings

- The crowded rule folded a column by a rest of its head (`by: 'part'`): it is now `by: 'shell'`, opened before a save
  and read as open from a stored layout.
- A part's rest is saved with the layout: a stored rested head now opens with the groups under it shown.
- The person's fold of a rested head over an open group had no effect under "from open only": it now becomes the
  person's and folds the column (the draft's H3).
- N60's fit needs no measure: the frame is a flex column, so the pane's node at `height: auto` is its header and
  content's length; `max-height: 100%` caps it at the side.
- Coalesced samples (N59) are the browser's: seen by hand only.

## Next

The author's look at `Shell/Folds › HeadAlone`, `Shell/Placements › PaneAsLongAsItsContent`, `Stage/Stage › PaintStroke`;
the PR message for review.

## Blockers and open questions

None.

## Verify

`pnpm test:unit packages/ui packages/struct packages/seq`; the instance's checks (`../../AGENTS.md`, Checks).
