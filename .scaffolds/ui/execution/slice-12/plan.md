# Plan: slice-12

The loop is slice-9's ([../slice-9/loop.md](../slice-9/loop.md)); the items are [checklist.md](checklist.md).

Work id `slice-12`. What an action does while it works, what a view shows before it has something, and the few parts
an inspector and a row lack. The author (2026-12-24): "are we missing a general primitive for async actions and just do
things ad hoc? if so, we should fix this!"; "we should implement these as general patterns where appropriate which we
later specialize."; "every action the user takes should have "instant feedback", even if takes longer".

The answer the audit found: the pieces exist, nothing joins them. The command manager knows every run and refuses a
second press; `Button busy` and `Pending` draw waiting; no part can ask "is this running?". So an app keeps it by hand:
4 `Pending` holders, 8 try/finally flags, 2 counters, 4 state machines, 12 silent chunk loaders in one app
(`struct/execution/slice-10/audit/async.md`). No new system: publish what the manager knows, let an
action carry it, let every part draw it.

First of the polish of 2026-12-24 ([the index](../../../workspace/plans/struct-polish.md)): Struct\*'s slice-10 builds on it.

## The needs, in the package's terms

| # | Need | Evidence | Stands |
|---|---|---|---|
| N61 | **Whether a command is running, for given values**, followed by any part, whoever started it. | `commands/run-queue.ts`: a published run has no args | missing |
| N62 | **An action that says it is working**: busy, progress, cancel; one of the app's own by returning its promise. | `components/action/action.ts`: no `busy` | missing |
| N63 | **One timing**: an answer at the press in the next frame, painted before the work starts; a spinner after a wait, shown a least time. | `button.tsx` 0 ms, `skeleton.tsx` 300, an app's own 500 and 1,000 | partly |
| N64 | **A button with words alone shows it is working**, at its width. | `button.tsx`: the spinner takes an icon's place | missing |
| N65 | **A form's button keeps the focus while it works.** | `action-footer.tsx`: native `disabled` | wrong |
| N66 | **One content state**: off, loading, empty, unavailable, failed, ready, for a row's line and a view's body alike. | `Loaded`, `Loading`, `ViewEmpty`, `ViewError` apart; no user of the first two in the apps | partly |
| N67 | **A lazy part that failed can be tried again**, wherever it is mounted. | `LoadOnce` has one user; 12 loaders by hand | partly |
| N68 | **A bar of a few actions**, words dropped, then the rest in "…", as room goes. | `status/fit-compact.ts`: one app's bar | missing |
| N69 | **A color tile that opens its picker where it stands**, in a row as in a form. | an app's private `PickedColor` | missing |
| N70 | **The keyboard stays the app's when the focused element is removed.** | `commands/root-keys.ts:122`: the focus on nothing is no one's | wrong |
| N71 | **A scale bar of the page's own**, told how much a pixel is, placed anywhere. | drawn in the canvas by `@molstar/graphics`: its font, its place | missing |
| N72 | **Actions look like actions**, at rest and not only under the pointer; what cannot be pressed never does. Words: a fill or an edge. An icon alone: its place (a toolbar, a row's end) may say it. A link: the action's color. | styles spec "never … ghost text", kept by toolbars only; `ghost` with a label and no icon in some twenty places | partial |

## Done when

- One command's button, menu row, switch and eye show the same waiting, whichever was pressed, and when a script ran it.
- Every part that takes an action has its working look set while the paint is still awaited and the command not yet called: a Node test
  per part, with a port held; one browser case for the paint itself.
- A second press on a switch on its way turns it back.
- Every control of Struct\* that sets a value does it by a key; two that show one value never disagree, while it is on its way and after it fails.
- An action given `{ command, values }`, or a `run` that returns a promise, waits, refuses a second press and says why, with
  no state of the app's own; a test per part.
- A picked row removed by an undo leaves the redo key working.

## The designs

| Design | Lanes |
|---|---|
| [drafts/activity.md](drafts/activity.md) → `design/activity.md` | RUNS, ACTIVITY, CONTENT |
| [drafts/edits.md](drafts/edits.md) → `design/activity.md` | EDITS |
| [drafts/scale-bar.md](drafts/scale-bar.md) → `design/components.md` | SCALE-BAR |

## Stages and lanes

### Stage 1

- **RUNS** (core): N61 and the manager's half of N63: args, `loading`, `cancellable`, `activity`, the paint before a pressed run.
- **ACTIVITY** (core, after RUNS): N62 to N65, the parts and the timing.
- Small: N70: the keyboard is the root's that last had a press or the focus; none at the start, so two apps never both answer.
- **EDITS** (core, after RUNS): a value set by a person goes through `Transactions` everywhere: where a key stands, the paint before its send, a cancel
  that stops.
- **CONTENT** (normal): N66, N67.
- **ROW-PARTS** (normal, beside CONTENT): N68, N69.
- **SCALE-BAR** (normal, on its own): N71, with the pure parts in core and graphics and its use in Struct\*.
- Gate 1, with Struct\*'s first lanes on it: density's button, the export's, a failed chunk's Retry.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| from a press to its answer painted, the thread then held 1 s | the browser tier (`pnpm -C packages/ui/core test:browser`, a case added) | 50 ms, no figure today | 1 |
| the package's entries | `node packages/ui/core/_measure/sizes.mjs` | within its bounds; the button's +0.5 kB gzipped | 1 |

## Gate 0

1. **The drafts** ([activity.md](drafts/activity.md), for actions; [edits.md](drafts/edits.md), for values, on the transactions there are).
   Recommended: as drafted.
2. **The answer in the next frame; 150 ms before a spinner joins, 400 ms at least.** Recommended: as a start, then judged by eye at Gate 1.
3. **A press on something already working?** Recommended: a button does nothing; a switch or an eye asks for the opposite (changed by the review).
4. **The scale bar** ([drafts/scale-bar.md](drafts/scale-bar.md)): the page's on screen, the canvas's in an exported image. Recommended: as drafted.

## Risks, and out of scope

- `Action` is what every part reads: a field added there reaches every app's toolbar. Its consumers' tests run on each merge.
- Out: a queue view, progress inside a menu.
