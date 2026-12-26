# Edits: instant feedback is the transactions' (commands §4.8), used everywhere and told where they stand

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-12. With activity.md: that one is for actions, this one for values. The author,
     2026-12-24: "for the instant feedback: we need to make this work with the optimistic updates/transactions too!", "ui
     transactions/optimistic updates should already be present to a degree". -->

## Intent

Whatever a person sets shows at once in every place that shows it, says while it is on its way, and goes back with its reason when it fails.

## What there is

`Transactions`: a value by key, laid over the true one in every reader (`optimistic`, Struct\*'s `overlay`), the latest sent, one step, rolled back
with a reason. The inspector's eye, params, clipping, move, measurements, settings, a channel's sliders use it. What is missing:

| Gap | Seen in |
|---|---|
| Many controls do not use it | the tree's eye (`scene-tree.ts`, `toggleVisible`) and State tree's run the command and hold a `Pending`; lazy rows' eyes, frames' and targets' options, Focus' options run it directly |
| Nothing says it is on its way | `state(key)` has `committing`; no part draws it |
| The first send can hold the thread before the value is painted | `update` calls `send` in the same task |
| `cancel` waits for the send in flight, it does not stop it | `#rollBack` drains; a `send` gets no signal |
| A key and its run do not know each other | the run has no gesture in `runs`, so no progress for a key |

## Decision

**D1. A control that sets a value edits a key; a control that does something runs an action.** Eyes, switches, choices, sliders, colors and fields are
the first kind, always. A direct `run` from one of them is refused by a test over the views, as is a `Pending` beside one.

- One key a value, made by its area (`cell:<ref>/visible`), so the tree's, the inspector's and State tree's eye are one.
- A row's eye that covers several nodes is one key of its own over them, one step.
- A lazy part's eye has a key from its stub: it stands at "on" while its code, its data and its computing are on the way.

**D2. A key says where it stands**: `TxState` gains `run?: CommandRun`, found by the gesture, which a run now carries. A part draws a key as it draws
an action (activity D3): on its way after 150 ms, progress when told, the reason beside it after a failure (`state(key).reason`, kept until the next edit).

- Only the committing are drawn: a drag held open is not "waiting".
- Under a subject (`under('cell:<ref>/')`) a row can say that something of it is on its way.

**D3. Painted before it is sent.** The value is laid over at once; then:

- the first send waits for the paint (activity's `painted` port);
- a later one waits too when the send before it took longer than a frame: a drag over slow work then shows each value before the next;
- quick ones go as now, so a drag over a cheap command gains no delay.

**D4. Cancelled for real.** `send(value, { gesture, signal })`; `cancel` aborts it, then puts back what landed. A command that does not read its signal is waited
for, as now, and the key says `cancelling`.

- **Pressed again on its way**: the second edit takes over. When the first has landed nothing and can be stopped it is cancelled and nothing is sent; else its
  value is sent after. One step at most, none when it ends where it began.
- **Undo** cancels the open ones first, as now. A long one computes as a `read` and then commits shortly (Struct\*'s SWITCHES), or the lane refuses the Undo.

**D5. What has no value yet is not faked.** An added thing shows when it is there; meanwhile the control that adds it answers, and its place says
"loading" (`ContentState`). A removed row is dimmed and inert by its key (`cell:<ref>/removed`) until it is gone, and comes back if refused.

- A value set whose data come later (a density turned on): the edit settles when the command ends, and `ContentState` carries on from there, in the same mark
  on the row, with no blink between.

## Rejected alternatives

- **A second optimistic layer in the parts**: two controls of one value would disagree; the overlay is under every reader already.
- **`asked` on a run**: the key's value is that.
- **Optimistic rows for added things**: a row with no ref cannot be picked, edited or undone.
- **Every send waits for a paint**: a frame of delay on each step of a cheap drag.

## Tensions

- An eye "on" over a slow server says what is not true yet: the mark says so, a failure takes it back.
- An exported image, a saved session and an agent read the committed value, never the laid over one: as now.

## Tests

Node, with a held `painted` port and a held send: shown, on its way, sent; pressed again; cancelled mid-send with and without a signal; failed, with
the reason at every reader; undone; retired. The rule of D1 over every view of Struct\* and its extensions. Perf: an update of a drag allocates no more than today.

## In the specs

| Decision | Where |
|---|---|
| D2 to D4 | commands › 4.8 |
| D1 | params › edits; Struct\*'s `design/ux-principles.md` |
| D5 | styles › 8.4 |
