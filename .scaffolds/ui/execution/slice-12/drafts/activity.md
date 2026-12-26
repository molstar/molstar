# Activity: every press answers at once, and what it does while it works is read from its runs

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-12. Revised the same day after a review
     (../reviews/activity.md): where the frame is waited for, what is matched, what a switch shows, who cancels. -->

## Intent

A person sees at the press that something started, in every place that offers it, and what came of it. An app or an
extension gets this by naming a command or returning a promise, with no state of its own.

## Precedents

- `CommandManager`: taken, `runs`, `press`'s refusal of a duplicate, progress, cancel. It lacks only the args.
- `Transactions` (commands §4.8): taken, the value asked for laid over the true one, put back with a reason when it fails.
- `Pending`: taken, counting by key; its place becomes inside the action. Not taken, one per view: two views of one thing disagree.
- Seq\*'s data tiles (`pending | failed`, retried): taken, a state that belongs to the data, not to who asked.

## Decision

**D1. What runs is the manager's, published.** Why derived: a second record of what runs would disagree with the first.

```ts
interface CommandRun {
  // added:
  readonly args?: CommandArgs;        // a form's too
  readonly cancellable: boolean;      // from the command's definition
  readonly quiet?: boolean;           // a preview, a drag's send: lights nothing
  readonly status: 'loading' | 'queued' | 'running'; // loading: a lazy command's code
}
manager.activity(action: CommandAction & { about?: readonly string[] }): ReadonlyState<CommandRun | undefined>;
```

Two questions, two rules:

- **May it be pressed now?** The manager's own test of a duplicate, exposed: a part never refuses what the manager would take.
- **Is it shown as working?** A run of the same command, equal on the keys the action names (`about: ['node']`; absent, all of them), quiet
  runs left out. Named keys, as an eye's next values are the opposite of the run's.

`manager.cancel(id)` is the one way to stop. A failure is not kept by the manager: D4 and D5 keep it where it is read.

**D2. An action carries it.** `ActionNow` gains `busy` and `progress`. Button, toolbar, footer and menu row draw it; `Switch` and `SwitchRow` take an
action too. An own action that returns a promise is made by a helper over `Pending`, once, by the model: two parts showing it agree. Each
part's own `busy` stays, for work that is no action.

**D3. Every press is answered in the next frame, however long its work takes** (the author, 2026-12-24: "every action the user takes
should have "instant feedback", even if takes longer"). One helper with injected timers:

| Moment | What |
|---|---|
| the next frame | the control itself changes. A button: pressed, its words dimmed, inert (`aria-disabled`, never `disabled`; `aria-busy`). A switch or an eye: at what was asked for, marked as on its way, still pressable |
| after 150 ms | the spinner joins, in the icon's box; over the words of a button that has none, at its width |
| once shown | drawn at least 400 ms; a button is inert only while the work lasts |
| the work done | what is true: on, or back to off with "Failed: …" beside it |

- **A switch stands at what was asked by `Transactions`**, as every value a person sets: [edits.md](edits.md).
- **A press on a switch on its way asks for the opposite**: it cancels, or where the work cannot stop, the opposite is queued. Why: a tree's row
  has no Cancel, and on-then-off works in the inspector today. A button's second press does nothing and is said.
- **The answer is painted before the work starts**, only for a press (a click, a key, a menu's pick) on a lane's `commit` or `output` run: it is `queued`
  at once and its turn comes after the paint. A transaction's first send waits once, its later sends never.
- **What does not wait**: a script's run; a run beside the lane (camera steps, full screen, XR), which may need the press itself; a drag's sends; a quiet one.
- **The paint is a port**, `CommandManagerOptions.painted?(): Promise<void>`: absent, nothing waits (Node, a headless plugin). The page's: a frame,
  then a task, given up after 100 ms, and none in a hidden tab, where frames never come and the lane would hang.
- **The answer is the control's own**, where the person looks; the status line adds to it, never stands for it. A menu closes on a pick: what
  it changed answers, and the row is busy if the menu is opened meanwhile.
- **What opens, opens at once**: a view, a menu or a form shows its frame and its placeholders before its code or data are in.
- **What follows the hand is not waited for**: a drag, a slider or a color moves its own mark each frame; the picture follows as it can.
- A press that changes nothing, or is refused, is answered too, with why.

Announced once, by the status line: a part's `aria-busy` is silent.

**D4. One content state**, read by a row's line and a view's body, so the two cannot disagree:

```ts
type ContentState<T> =
  | { state: 'off'; offer?: string; action?: Action }
  | { state: 'loading'; what?: string; run?: number } // cancelled by `manager.cancel(run)`
  | { state: 'empty'; why: string; action?: Action }
  | { state: 'unavailable'; why: string }
  | { state: 'failed'; message: string; retry?: Action }
  | { state: 'ready'; value: T };
```

`ViewContent` draws it, on `Loading`, `ViewEmpty`, `ViewError`; `LazyPart`, over `LoadOnce`, gives code the same states. The
words are the app's; the package gives "Off", "Loading…", "Failed: …" as defaults.

**D5. A failure that lasts stays with its thing**: said once in the status line, and kept at the row or view that failed until
it is tried again. A form's failure stays the status line's alone.

## Defaults

With no setting: as D3. A quick action (under 150 ms) shows its answer and its result, no spinner. In dark and high contrast: the button's own colors.

**Mock**: `Design/Mocks/Activity`: a button, a menu row, a switch and an eye on one command; a delay of 50, 300 and 3,000 ms; failing; cancelled.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| wait before the spinner | 150 ms | a quick toggle never flashes | 0 to 300 |
| least time shown | 400 ms | seen, not a blink | 0 |

## Rejected alternatives

- **A new task store beside the manager**: two records of one run.
- **`busy` left to each view**: what there is now, and why the same command waits in one place and not in another.
- **A silent wait before anything shows**, so that a quick action does not flicker: a person presses twice in it. Only the spinner waits.
- **The state of a run by any subset of its values**: Download would spin with the quiet preview, an eye would be inert while a radius is dragged.
- **A frame yielded inside the command, or before each command**: a task is paired with its run on the tick it starts (Struct\*'s `tasks.ts`), and a
  second run would take its place.
- **Every press awaited by the part**: a run started elsewhere would show nowhere.

## Consequences

`Action`, `Button`, `ActionFooter`, `ActionToolbar`, menu rows and switches gain the waiting look; styles §8.5 (a row's async state)
becomes every action's. Apps drop their holders.

## Tensions

- A switch that stands at "on" before it is on says something not yet true: settled by the mark that it is on its way, and by going back when it fails.
- A frame yielded before each command costs up to 16 ms: paid only as D3 says.
- A command run by a script lights a button nobody pressed. Carried: it is true, and says why the button is inert.
- Two controls with different values of one command: only the matching one waits, but both may queue. Settled by `about`.

## In the specs

| Decision | Where |
|---|---|
| D1, the paint | commands › 4.7, 7 |
| D2, D3 | action › 1, 3, 4 |
| D4 | styles › 8.4 |
| D5 | styles › 8.5 |
