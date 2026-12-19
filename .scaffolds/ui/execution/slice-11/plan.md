# Plan: slice-11

The loop is slice-9's (`../slice-9/loop.md`): one lane, a commit an item, each new test shown failing without its fix.
The items are [checklist.md](checklist.md).

Work id `slice-11`. Three needs of an app that composes the shell over a canvas (N58–N60,
[sources](../../sources/README.md)): a tool's drag that hands on every sample the pointer made, a pane beside the
content as tall as what it shows, and a column's head that rests while the groups under it stay open. The first is
small and additive and is built; the other two change how the shell lays out and folds, so each is a design and a mock
first ([drafts/](drafts/)), built only once the author agrees it.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` to `slice-10` | designs to small gaps | each with its plan |
| `slice-11` | a canvas app's drags, panes and folds | N59 built; N60 and N58 designed, mocked, at Gate 1 |

## The items

| # | Need, in the package's terms | Approach | Test (lane) | API |
|---|---|---|---|---|
| N59 | A claim's `move` carries one point (`StagePointer`: x, y, modifiers): a tool that lays a stroke (paint, a lasso, a freehand path) loses every sample the browser coalesced into the frame's one `pointermove`, and the samples inside the click's slop (4 px), and has no time to space or weigh them by. | Each `move` is a `StageMove`: the pointer as before, with `time` (the event's `timeStamp`) and `samples` (`StageSample`: x, y, time), every position the pointer passed through since the last move told, oldest first, the last the move's own point; the slop's samples come with the first move; a modifier's repeat has none (the pointer did not move). From `getCoalescedEvents()`, the event itself where there is none. Fields added to what a move gets: a tool that reads x and y sees what it saw. | `stage/_test/stage-tools.test.tsx`: the coalesced samples in one move, the slop's with the first, a repeat's none, the release's (quick) | additive: `StageMove`, `StageSample`; `StageClaim.move(at: StageMove)` |
| N60 | A pane placed beside the content takes its side's whole extent across (the region's split: `region-sizing.ts`, a node's size along its split only), so a view whose content is short across (a square plot 240 px tall in a 900 px pane) leaves the rest of the pane empty, where a band's extent is its content's (`bands.setContent`). | **A design first** ([drafts/beside-fit.md](drafts/beside-fit.md)): the options, the recommendation, the spec's change, the API; a mock in `Design/Mocks/`. | after Gate 1 | after Gate 1 |
| N58 | A side column's head folds the column whole (`folds.ts`: `isFolded`, `containerFolded`; shell §3.3): an app that rests the head (it has nothing to show now) folds the groups under it, which do. | **A design first** ([drafts/head-alone.md](drafts/head-alone.md)): a new fold place for the head, touching the folds, the rail and the left edge; a mock in `Design/Mocks/`. | after Gate 1 | after Gate 1 |

## Gate 0

Taken as recommended, by the lane rules (the smaller additive change, recorded here):

1. **N59: fields on the move, not a second callback** (`moves(batch)` beside `move`): one path, so a tool never decides
   which of two it was told, and a tool that reads x and y is unchanged. Rejected: a lazy `samples()` (the events are
   gone by the time a tool reads it later; a copy is made either way).
2. **N59: the slop's samples with the first move**: a stroke starts at the press, so the samples the slop held back are
   its first ones; a click (no move) gets none.
3. **N59: a sample is a position**: one equal to the one before (a release where the last move was) is not a sample
   again; the move is still told as before.

The package is unreleased: none is a break.

## Gate 1 (N60, N58)

2026-12-19: agreed as recommended ("go as recommended on both, build U129 and U136"). Two departures in the build:
N60's fit is laid out by the style at the content's length, not measured by an observer (nothing to loop, nothing to
read); a stored shell fold (`by: 'shell'`) reads as open rather than refusing the layout.

The author plays each mock and answers its draft's questions. Agreed, the draft goes into `design/shell.md`, its items
into the checklist, and its lane builds it.

## Testing strategy

N59: quick (jsdom), the coalesced list given on the event (jsdom has no `getCoalescedEvents`). The story is a stroke drawn
from the samples, with a count of moves and samples, for a look by hand in a browser (coalescing is the browser's). N60,
N58: their mocks now; their tests in their plan after Gate 1.

## Done when

N59: its test passes and fails without it; stage §3.4 says it; its story. N60, N58: the drafts and the mocks, the
questions put to the author. Quick ui, struct and seq, `tsc -b`, lint, format, the workspace check pass.

## Out of scope

Predicted samples (`getPredictedEvents`): drawn ahead and taken back, a look of the tool's own, asked by nobody yet.
