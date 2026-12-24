# Log: the specification

`packages/ui/core/src/log/`: a generic log any app or view keeps (a console's output, an import's report, an agent's
actions), and its view. Code comments cite its sections (`log §2`).

| File            | What                                                                               |
| --------------- | ---------------------------------------------------------------------------------- |
| `log-model.ts`  | `LogModel`, `LogEntry`, `LogFilter`, `boundLog`, `passesLog`, `isProblem` (§1, §2) |
| `log-view.tsx`  | `LogView` (§3)                                                                     |
| `log-entry.tsx` | `LogEntryWhole`: an entry read whole, under the list (§3)                          |
| `log-icons.ts`  | `LogKindIcons` (§3: apart, so a status line draws them without loading the view)   |

## 1. The model

- **DOM-free** (headless): no document, no frame; a script, a test or a headless host writes and reads the same model.
  Its clock (`now`, public: what writes beside it reads the same time) and its scheduler (`schedule`, a microtask by
  default) are injected.
- **An entry**:
  `{ id, kind: 'info' | 'success' | 'warning' | 'error' | 'debug', text, time, source?, detail?, code?, count?, context?, action? }`,
  plain data (`save()` gives the entries; they survive JSON). `code` is the app's code for what exactly happened;
  `context` the app's own keys (a run, an open); `action` a command the app runs ("Retry": its label, command id and
  params); `count` a repeat's (§2). Why here: one entry type for an app's log and its views, not fields kept beside it
  by id. `time` is ms since the epoch. No `source`: a message (what a status line showed); a source: what wrote it (a
  filter each).
- **`entries` are oldest first** (newest last). Why: a log reads down, and the view keeps its end in view.
- `sources` are the sources as first written (not sorted), told only when one is new: the filters do not move while
  entries come. A source whose last entry the bound drops is forgotten (it comes back, at the end, when written again);
  a filter on it goes back to every source. Why: ids in source names grew the list and the toolbar without limit.
- `filter` is `{ kinds?, source? }`: the kinds shown (any of them; none: every kind) and the source (a name, `null` for
  the messages, absent for every source); the two combine (`LogAll`, `LogProblems` = warning and error).
  `toggleKind(kind)` (from every kind: that kind alone; else add or take out; the last out: every kind) and
  `setSource(source)` keep the other half. Why kinds and source apart: "errors from Transforms" is a question people
  ask, and a kind is what a person scans for. It and a text `query` (case-insensitive, over the text, the detail and the
  source) are the model's, one for every view of it, so a status line can open the log at its problems. `filtered` is
  derived from them.
- `read(id)` opens an entry to be read whole, `reading` is that entry as it is now (undefined: none, or the bound
  dropped it), one for every view, so a status line opens the log at its message; `latest(text)` finds the newest entry
  of a message's words (one shown but logged by what failed). `read(id, back)`, from a press elsewhere, also asks for
  the focus (`focusing`, until a view says `tookFocus()`), `back` the way back to what was pressed.
- `clear()` forgets the entries and the sources; a filter that named a source goes back to every source.

## 2. Writing and the bound

- **`write` is batched**: an entry gets its id and time at once, and lands in `entries` at the end of the task with the
  rest of its burst: one change, one copy of the list. `flush()` (and `save()`) writes what waits now. Why: a load
  writes hundreds of entries in a task; one change a burst keeps the view and every reader at one pass.
- **`repeat(id)` raises an entry's `count`** (absent: once; `time` stays the first's, so the order holds), batched as
  `write` is, in its place; an entry the bound dropped is none (undefined: the app writes it anew). Why: a warning a
  hundred times is one entry with its count; which entries are repeats is the app's rule (its code and run).
- **One bound** (`size`, 300) for every source together: past it, the oldest entries go, warnings and errors last, so a
  burst never pushes a problem out while anything else is left to drop; only when the problems alone fill it do the
  oldest problems go, and the newest entry still stays (`boundLog`, one pass). Why: a log full of problems hid every new
  message, the one just written included.
- Guarded: a burst of n and 4n entries, and n entries into a bounded log ten a flush, grow about linearly
  (`_test/log.scaling.test.ts`, the heavy lane; the quadratic control is caught).

## 3. The view

- Words: `labels?: Partial<LogViewLabels>` over `DefaultLogViewLabels` (the filters' names and tooltips, the list's
  name, the empty lines, an entry's description: its time format and separators); the model writes no text of its own.
  No `label` prop: one way to name the list (`labels.list`).
- `LogView` fills its parent (a flex column; styles §8.4: a view that virtualizes fills the body). A `ViewToolbar`: a
  few icon toggles, each named by its `aria-label`, said in its tooltip, `aria-pressed`: All, Errors, Warnings, Info,
  each kind with its count of entries beside its icon, in its name (what is seen is in the name) and in its tooltip
  (none: no number); then More filters, the shared menu under its button inside the panel (`openMenu`: no title, the
  button says it; Escape with the focus back, a press outside; a row run closes it) with the other kinds (Success,
  Debug) and, once something wrote with a source, a group of Messages and a source each (run again: every source; the
  filter's own source too while nothing writes it, a kept filter from an earlier session: checked, so it can be
  cleared), checkable rows with their state; its button pressed while a choice in it is on; then the text filter
  (`TextInput search`: Escape empties it). No Problems toggle: `LogProblems` is the warning and error toggles pressed,
  what a status line sets. Why these icons: the problems are what a person opens a log for (a toast is a warning or
  worse), Info the runs' results (what a status line said); All goes back from any filter in a press. A press is the
  person's choice, told to `onFilter` (the app keeps it); a filter set otherwise is not. Then the entries.
- **The entries are a `RecycledList` of `ViewRow`s**: one line each, a kind icon (its color by kind), the text cut
  (styles §10), the detail, code, source and time as the description, the whole in the row's side tooltip
  (`data-tip-row`); trailing, clear of the details, a repeat's count (`×3`) and, with `onAction`, the entry's action as
  a quiet button (the app runs its command). The text filter finds the code too. Why: a long session's log costs a
  screenful of rows, and scrolling re-points them.
- **An entry whole**: a press on a row (its action apart), by mouse or touch, or Enter on it, opens its entry under the
  list: its text and detail wrapped and selectable, its code, source, full time and count, its action, a close; at most
  half the view, then it scrolls (a `ScrollArea`). Again, its close or Escape closes it. A row carries its entry's id
  (`data-log-entry`). **Read from elsewhere** (`read`'s `back`), the entry takes the focus once it is drawn, also in a
  view that still loads. **Ended with the focus in it**, by whatever ends it (its close, Escape, the log cleared, the
  bound, the app), the focus goes back to what was pressed, else to its row, else (hidden by the filter, gone) to the
  list (`tabindex` -1). Why: who presses Show wants to read it, and Escape works only where the focus is. **By
  keyboard** the list is one Tab stop (the row last focused, else the one read, else the newest made; then its action):
  ↑ ↓ Home End go between rows, also those not made, and what is read goes along. Why under the list and not in it: rows
  of one height are what keeps a long log cheap, and an entry stays in its place while others come. **Said once**: the
  row's button has all the words of the entry, the drawn text is hidden from a reader, and what is read whole is no live
  region.
- **Kept at the bottom**: while the list ends in view, no row has the focus and no entry is read, a change scrolls to
  its new end once a frame (`frames`, the scope's); scrolled up, it stays. The scroll is heard in the capture phase on
  the view's root (read only).
- `role="log"` with `aria-live="off"`: a log is live by default, but each message is said once, by a status line's
  polite region.
- Empty: "Nothing is logged yet." or "Nothing matches the filter." (`ViewEmpty`).
