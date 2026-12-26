# Status: the specification

`packages/ui/core/src/status/`: what a status line shows (the latest message, running tasks) and its views. Code
comments cite its sections (`status §2`). The app places the line (a stage's bottom-left slot); the views are
standalone.

| File                | What                                                                   |
| ------------------- | ---------------------------------------------------------------------- |
| `status-model.ts`   | `StatusModel`, `StatusMessage`, `StatusTask` (§1)                      |
| `status-line.tsx`   | `StatusLine`, `StatusPill`, `TaskPills`, `TaskPill` (§2)               |
| `task-list.tsx`     | `TaskList`, `cancelTask`, `TaskListLabels` (§2)                        |
| `focus.ts`          | `focusBack`, `keepFocus`: a press's way back, what goes with the focus |
| `selection-bar.tsx` | `SelectionBar`, `SelectionKindCount`, `SelectionMoreOptions` (§2)      |

## 1. The model

- **DOM-free** (a `ReactiveModel`): its fade's timer is injected (`timers`, the globals by default), so Node tests and a
  headless host run it; `retire()` clears it.
- **Messages**: `post(text, kind, { detail })` shows a message (`current`), says it (`spoken`) and writes it into its
  log (`log`, a `LogModel`, given or its own: no source, so the log's Messages source shows them); `log: false` shows
  and says it only (what failed wrote it already, a cancel logs nothing), its id below zero, its time the log's clock.
  It fades after its time (`StatusMessage.ms`, `messageMs`): `fadeMs` (`DefaultFadeMs`, 3000; `setFadeMs`: the app's
  setting, the viewer's Settings › Appearance › Messages), twice it for a step costly to redo (`post(…, { costly })`: a
  load, a removal), more for a long message (40 ms a character past 60), at most three times `fadeMs`; **an error never
  fades** (it stays until `dismiss`). A newer message restarts the fade; a stale fade never hides a newer message
  (`dismiss(id)`). `hold(id, on)` pauses its fade while the pointer or the focus is on its line and resumes it with the
  time left. Why about 3 s: most actions are read at a glance; one whose Undo matters more stays longer, and hovering
  holds any.
- **A message's own time** (`post(…, { ms })`): how long this one stays, in place of `messageMs`'s: `ms` at the default
  setting, scaled by the person's (`fadeMs / DefaultFadeMs`), so one who asked for longer messages gets it longer too;
  the cap of three times `fadeMs` does not bound it, `costly` and the reading time add nothing. An error still never
  fades; a value not positive and finite is ignored. For a message whose actions are an offer to read and answer (about
  20 s). Why asked for and no default for every message with actions: routine messages carry actions too (an Undo on
  each change), and each would stay on the line long after it was read.
- **A message's actions** (`post(…, { actions })`, each an action, action §1: its own, or a command's read through the
  line's `source`): what it offers to do about itself (a failed command's Retry, a Show that picks what failed). Kept on
  the `StatusMessage`, so a press dismisses that message unless the run posts again (a Retry failing anew keeps its new
  message); an error with actions still stays until dismissed. **A message with an action has a ✕** (`labels.dismiss`,
  "Dismiss"), as an error has, after its actions and reached by Tab; a press elsewhere on the message never dismisses it
  (a stray click near Undo keeps it). A message with no action has none and fades. Why: an offer the person read and
  does not want goes at once. **The message gone with the focus in it** (its ✕, an action that dismissed it) gives the
  focus to the message that replaced it, if one did (a Retry failing anew: its button of the same words, else its first
  action), else to the line's `returnFocus(line)` (in a stage, `stageCanvas`: its canvas, stage §2), else to the line's
  next focusable part (a task's Cancel); with none of them the browser's. A focus already moved elsewhere stays. Why: a
  keyboard ✕ left the person on the body, Tab starting over from the page's top. The detail (`detail`) is what to do
  (the hint) or how long it took. Why: a command's failure is posted here, never inline in the form it came from (the
  form keeps its height), so what to do about it must be here too.
- **A message's scope** (`post(…, { scope })`, a plain string the app chooses: a pane's id, a document's): when the app
  shows several status lines (a stage a pane), the message shows in the line of its scope, not where the command came
  from (a shared toolbar acting on the active pane posts with that pane). One message on show at a time, wherever it
  shows. The status model knows no panes. Why: a result belongs next to what it changed.
- **Shown, not said** (`post(…, { spoken: false })`): a message whose part said the same words already (a help view's
  key change, shown and logged too): one path speaks, whatever the timing.
- **`spoken`** is what the status says (by the announcer, dom §7): the latest message posted or announced; the same
  words again get a trailing no-break space, so they are said again. `announce(text)` says without showing or logging (a
  selection's result).
- **Tasks from two writers**: `setTasks` mirrors one source whole (an app's task list); `putTask`/`removeTask` add one
  by one (an extension loading). `setTasks` never drops a put task. Overlay tasks (`overlay`) hold the whole app: in
  `tasks`, not the line's.
- **A task's wait** (`taskWaitMs`, default 0: none; an app's half a second): a task shows once it ran that long, by its
  own timer (the injected ones), its parts with it, as they are then; one that ends before is in none of the states, and
  its progress meanwhile wakes nobody. A part on show stays so under a root that comes later. **A root that shows past a
  wait is said once**, by its label, never its progress; without a wait none is. Why: a short run's pill is a flash, and
  a person who does not see one that lasts should know that something runs. Why in the model: every app that mirrors its
  runs needs it.
- **Tasks with parts**: a task's `parent` makes it a part of that task (a load's download, parse, build): `taskIds` are
  the roots (a task whose parent is not listed is one), `parts(id)` a task's parts' ids, `taskTree` every task depth
  first with its level (a tasks view's rows); each told only when the ids change. Why: one source of tasks for the line
  (the roots, their parts inside) and a view of everything running.
- **Kept by id**: `taskIds` (the line's, told only when the ids change, not on progress) and `task(id)` (one task's
  record, root or part, a `KeyedState` key). Why: a task's record is replaced on every progress event; a pill made anew
  restarted its spinner and replaced its Cancel under a press.
- Guarded: a burst of n posts and n progress events grow about linearly (`_test/status.scaling.test.ts`, heavy lane).

## 2. The views

- **`StatusLine`**: a column growing upward: `spoken`'s changes said by the announcer (dom §7; not the tasks' progress),
  the message as a `StatusPill` (a button when `onOpenLog` is given: it sets the log's filter, `LogProblems` for an
  error, else `LogAll`, opens the message's entry whole there, log §3 (one shown only, `log: false`: the newest of the
  same words), then calls the app; the entry takes the focus and Escape gives it back), the task pills, then `after`.
  Ink on what is behind it, no frame, a halo of the background (`--msui-status-ink`, `--msui-status-halo`). **On a stage
  each line has the toolbar's surface** (`--msui-status-surface`, `-float`, `-pad`, set by the stage). Why: a success's
  green on a green cartoon is not read through any halo. **`scope`** (several lines): `{ id }` shows that scope's
  messages; `{ rest: true }` the messages without a scope, the tasks and what is said (one line in the app takes the
  rest, so nothing is said twice); both on one line (the app's own stage). No scope: everything (one line in the app).
  **`returnFocus`**: where the focus goes when the message or a task's pill goes with it (§1).
- **`StatusPill`**: an icon, its text and its `detail` muted after it (one sentence to a reader: a space between; cut
  together), what follows, its `actions` as quiet buttons (the message's ink, strong, a row high, their labels never
  cut), a ✕. **One line**, always, whatever the text holds: a row high, what does not fit cut after a whole word, then
  "…" (`wholeWords`, styles §10); line breaks, controls and unseen characters taken out, 400 characters at most on the
  line, in its tip and said (`oneLine`). Whole in its tip by pointer and by keyboard, and in the log, which a press
  opens (`onClick`). Why: it lies over the picture, and its words are often another's (a server's answer, a file's
  error): one that wraps covers as much as they are long (the author, 2026-12-26). So a message says first what
  happened, in few words, and never what its action's button says beside it. One with a ✕ is as wide as a task's pill at
  least. Why: the ✕ is at one place from a task's pill to the message it ends in. A task's pill is two lines always: its
  words change as it runs, and a line more or less at each step would jump. **Its actions keep their words** while the
  message is whole beside them; else those with an icon drop them first (icon only, `data-compact`: the label still
  their name and tip; one without an icon keeps them), measured, not estimated (`fitCompact`, `components/action-bar`),
  again when its text changes and when its room does. Why: an error's Retry is read, not guessed from a picture; and two
  actions that never shrank left a message on a narrow stage a word. Focus order: the body (a button when it opens the
  log), the actions, the ✕; no button in another. The announcer says the text only, once, not the buttons (they are
  reached by Tab). An action's label is the app's words (the message's), so `labels` has none. The detail's ink:
  `--msui-status-muted` (a stage may set it), else the muted text. A message that fades shows its time as a subtle ring
  running around its first action (Undo, Restore: `countdown`, the message's `ms`), never a bar under the message (it
  read as an underline out of step with the button); none without an action (the time still runs). It is paused while
  the pointer, moved there (a line that came under a resting one goes in its time: input §1), or the focus is on the
  line (`onHold`, the model's `hold`); an error has none. Under reduced motion the ring stands still, full, and the time
  still runs. With `autoDismiss` (ms) the line keeps its own timer, the same ring (the scope's `restartable`: paused
  with hidden UI, gone with the line). An action may carry an icon (`icon`) before its label. **With nothing to press, a
  cut message is a stop of the keyboard** (its tip, as a held finger's, has the whole; there is no log to open). **A
  message still cut is whole on hover**, its detail with it, then what a press does ("… · Show the log"; styles §10, cut
  text); uncut, the tip is the press's alone, and a pill with no press has none. Why: the words said once and gone are
  the ones most worth reading, and the log is a step away.
- **`TaskPill`**: made once per id (`For` over `taskIds`), one `watch` writes it. Its first line is its label; its
  second what it does now (`StatusTask.detail`, the app's: "Waiting for the server"; else the share, `labels.progress`;
  empty, its height kept, while indeterminate with no detail), its parts and its progress bar (`role="progressbar"`,
  hidden when indeterminate); and whether Cancel shows (hidden by its attribute; the click reads the latest `abort`);
  its parts muted, each its label and progress (`labels.progress`), one made per id. **Short of room**, the label is cut
  in its middle (`CutMiddle`), whole in the tip; the second line as every cut text (styles §10). Why two lines: on one,
  in a pill of a fixed width, the words took the room of the name, the one thing that says which task it is. **Pressed**
  (`onTask(id, pill)` on the line, `TaskPills`, `TaskPill`; none: no button; `data-task` is its id): anywhere on its
  body, or its button's Enter, the app only shows its `TaskList`: the line asks for that task
  (`StatusModel.showTask(id, back)`), so its row comes in view with the focus, also in a list that still loads, and
  Escape there gives the focus back to the pill (`TaskPill` alone, with no model, asks nothing). A pill or a row that
  ends with the focus gives it to `returnFocus`. The button lies under the text and is named by the task alone. Why: a
  name with the progress in it is said at every step while it has the focus, and a progress bar inside a button is not
  read as one. **Its ✕ stays where it is until it ends**: a pill's width is fixed (72 units, the line's at most), not
  its text's; `TaskPills` gives each a place, a new one on top or in a place left empty, and one that ended leaves its
  place empty while another is above it. A task that could be cancelled and no longer can keeps its ✕, inert
  (`aria-disabled`), with its name and focus. Why: a press on the ✕ of a pill whose words changed hit nothing, or
  another's. Its place takes no press for a moment after it (`restPlace`, dom §6).
- **`StatusTask.listOnly`**: a part for the tasks list only, not a part in its root's pill (an engine step); the pill's
  words are an element of their own, so the label is cut first.
- **`TaskList`** (`task-list.tsx`, a module of its own, so an app's start does not load it): the running tasks as a list
  (`taskTree`): a `ViewRow` each, its parts a level in, its label, its `detail`, else its progress or "Running" as the
  description, a Cancel named after it (`cancelTask`: the task's own `abort`, else its nearest ancestor's, a part
  stopping with its task; greyed when none can); nothing running, `labels.noTasks` (`TaskListLabels`). An app places it
  (History's head).
- **`SelectionBar`** (`selection-bar.tsx`, a module of its own), for a stage's `row` slot (stage §2): the selection in
  the app's words (`label`, a state; empty or none: `labels.count(n)`, "3 items", "24,512 items": `formatCount`, plurals
  by `Intl.PluralRules`) with its count (`count`), whole on hover while cut (styles §10, cut text: with a `focus`, the
  tip says what a press does and the cut words before it); a press on them runs the app's `focus` (none:
  `aria-disabled`, so their tip still shows), its clear `clear` (`square-dashed-x`, a dashed outline crossed out; a
  close or a dismissal stays `x`. Why: an `x` on a clear reads as a close), past one kind (`kinds`:
  `{ id, label, count }`), a **Narrow to** button per kind with its count (`narrow(id)`); then the app's first actions
  (`actions`, a state of actions, action §1, with an `id` and a `hint`; `source` reads a command's: greyed with their
  reason while blocked, made once per id so a reason that clears keeps the button and its focus; an action's sentence,
  its reason while blocked, else its `hint`, is its accessible description, the tip kept); ⋯
  (`onMore(anchor, { side, keyboard })`) for the selection's menu, which the app opens through its menu routes
  (context-menu §3: `{ above }` or `{ below }`; the bar imports none) on `side` (`menuSide`: `above` in a stage's bottom
  row; default `below`), its first row ringed when `keyboard` (a key's click, `detail` 0). **A toolbar**: one Tab stop,
  ← → between its buttons (wrapping; Home, End; `rovingFocus`, dom §7), the stop kept while the bar is hidden; a press
  that removes its own button (a Narrow to leaving one kind, an action gone) gives the focus to the next, else the
  previous (`keepFocus`); the bar gone with the focus (its ✕) gives it to the app's `returnFocus()`, else leaves it.
  Nothing is drawn while `count` is 0, so the stage's row holds no bar and the status keeps its line. **One line**: a
  raised surface a header high (a stage's row: as high as its line, stage §2) that never wraps; short of room, its
  actions drop their words first (icon only, `data-compact`: the label still its accessible name and its tip; an action
  without an icon keeps them), then its words cut (styles §10), then a Narrow to (its words before its count, clipped:
  never over the next button); the ✕ and ⋯ never shrink. Measured, not estimated (the words whole and nothing past the
  bar's width, with the actions' words): again when what it shows changes (a microtask), and when the room it has does,
  once a frame (every box it sits in up to the page's is observed: a stage's row sizes to its content and never sees the
  room it gains); one forced layout while its actions show their words, two while icon only. Why: the shell's slots
  yield by cutting, never by wrapping or overlapping; the words carry the count (a count cut to "49 fi…" while the
  actions kept their labels), and an action's icon and tip still say what it does.
- **SelectionSummary** (`selection-summary.tsx`): the selection bar's content with no surface of its own (its host's):
  the same words, ✕, Narrow to, actions and ⋯, the same keys and one line; its buttons take the host's button height
  (`--msui-button-height`, a row without one: the bar's a row, the toolbar line's 28, stage §3.2). Its words cut at
  their end (default) or in their middle (`cut: 'middle'`: `CutMiddle`, styles §10, the count at their head kept whole
  and their end kept). `size`: its words' type, `md` (default, the bar's) or `sm` (a toolbar's: the line's subject, as
  its other buttons). `stop`: where its Tab stop is, kept by a host that hides and shows it. Not drawn (a host's other
  form shows: inside `[hidden]`), it reads no layout; its boxes resize as it shows again. `SelectionBar` draws it in its
  frame (a raised surface a header high, `SelectionBarProps` its props but `cut`, `size` and `stop`), its behaviour
  unchanged. Why one part: the bar and a toolbar line's subject say a selection one way, and a fix lands in both.
- **Text is the app's**: `labels` (`StatusLabels`, `DefaultStatusLabels` English) on `StatusLine`, `StatusPill`,
  `TaskPills`, `TaskPill`, `SelectionBar`, `SelectionSummary`, one prop on each (no per-string props); parametrized ones
  are functions. A task's Cancel is named after its task (`cancel(label)`, `Cancel Loading file`): two running tasks'
  buttons are told apart.
