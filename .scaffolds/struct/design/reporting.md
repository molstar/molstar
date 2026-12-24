# Reporting: tasks, codes and one log

[commands.md](commands.md) links here for what a run reports.

## Intent

A person sees what the plugin is doing (a load with its progress, a computation they can cancel), what went wrong
and how to fix it, and what an open skipped, in one place; a host gets the same as data. This draft relates the
pieces the other drafts name in passing (tasks, cancellation, result codes, issue codes, the log, issues, toasts) as
one model.

The plugin's part: tasks, results, codes, the log, issues. The viewer's: the status column, toasts, the Log view, an
open's "Show issues".

## Precedents

- **The Mol\* plugin engine's tasks and log** (a task manager with progress and abort; a log of messages; toasts):
  taken, nested tasks with progress and abort, the log's severities. Not taken: toasts as their own channel beside
  the log.
- **`@molstar/ui`'s `StatusModel` and `LogModel`**: taken whole as the views' models; the plugin's log and tasks feed
  them.
- **Web platform cancellation** (`AbortSignal`): taken as the one way to cancel.

## Decision

### Tasks, progress and cancellation

```ts
interface StructTask {
  id: string; label: string;            // "Loading 1CBS", "Computing interactions"
  parent?: string;                      // nested: a load's download, parse, build
  run?: number;                         // the command run it belongs to (plugin.events.command's run id)
  progress?: { current: number; max: number } | 'indeterminate';
  cancellable: boolean;
  started: number;
}
```

- `plugin.models.tasks` holds the running tasks (a `KeyedState` by id), fed by command runs and the engine's task
  manager (through the bridge). A command run is one task; its work inside (the engine's tasks) are its children.
- **Every run takes a signal**: `plugin.commands.run(id, args, { signal })`, and `CommandManager.run` passes it to the
  command; the engine's runtime context is aborted by it. A run cancelled before its effect lands returns `aborted`
  and restores its checkpoint (all or nothing). A command that cannot be cancelled once started says so
  (`cancellable: false` on its definition); its task shows no Cancel.
- **Progress from inside a run**: a command reports through its run options' `onProgress({ current, max, label? })`
  (`run`'s fourth argument), which updates the run's task and calls the caller's own; a long run's units are its own (an export's tiles, a video's frames, a fetch's bytes,
  'indeterminate' until a size is known). A host finds a run's task by `run`, and `plugin.events.command` carries the
  same id.
- **A host's own work is a task too**: `plugin.runTask` (the author, 2026-11-25, asking for v5's `runTask`: "yes add
  runTask"), in two forms: a `@molstar/core` `Task<T>` (its `RuntimeContext` bridged to the task: its progress is the
  task's, the task's signal aborts it), or a label and an async function given a `TaskContext` (`progress(…)`,
  `signal`). Either is one `StructTask` in `models.tasks`, shown and cancelled as a command's is; called inside a command
  run it nests under that run, as the engine's tasks do (`options.parent` names another). It records no history step
  and undoes nothing: work that changes the session is a command, and `runTask` is for computing and reading (an
  analysis, a fetch, a conversion). `options`: `signal` (the caller's, aborting it too), `cancellable` (default true),
  `parent`. A failure rejects the promise and is logged with the task's label; an abort rejects with `aborted`, never
  logged as an error.

```ts
interface TaskContext { progress(p: { current: number; max: number; label?: string } | 'indeterminate'): void; readonly signal: AbortSignal }
interface RunTaskOptions { signal?: AbortSignal; cancellable?: boolean; parent?: string }
```

- **Shown after a delay**: a task is drawn only once it has run `config.reporting.tasks.showAfterMs` (500), so quick runs never flicker; progress is updated at most once a frame.
- **Cancel is the signal, only**: a task's Cancel (the status column's, a view's own, History's task pill) aborts the
  root run's signal; children are cancelled with it. There are no `*.cancel` commands; a host aborts its own call.
- **Tasks with parts** (slice 2, `@molstar/ui`'s status tasks with `parent`): the status column shows a root task
  with its children as its parts and the root's Cancel; History's head lists every running task, each with its Cancel
  (the root's signal). A host task's context carries its id, the `parent` of the parts it starts.

### Two code systems, one meaning

| | Result class (`@molstar/ui`'s `RunErrorCode`) | Specific code (`struct.<area>.<what>`) |
|---|---|---|
| what | how the run ended, for control flow | what exactly happened, for programs and people |
| values | `invalid`, `blocked`, `not-found`, `aborted`, `failed` | `struct.data.unknown-format`, `struct.session.v5.unknown-kind`, `struct.view.unsupported`, … |
| where | `StructResult.code` (ui's `RunOutcome`) | `StructResult.detail.code` on a failure; `Issue.code` on an issue |

- A failed result carries its class and, where one applies, a specific code with message and hint:
  `{ ok: false, code: 'blocked', detail: { code: 'struct.view.unsupported', … }, message, hint }`. A host branches
  on the class and logs the specific code. The classes are ui's (GATE 1): a need missing is `blocked`
  (`struct.command.needs-missing`), a target in several structures and a destructive run without `confirm` are
  `invalid` on their field (`struct.target.ambiguous`, `struct.command.confirm-required`; commands.md, Results and
  errors).
- **Cancellation is the `aborted` class** with no specific code; it is never logged as an error.
- **The catalog**: every specific code is listed in the plugin's `_spec` by area (code, class, message template, hint,
  when), and an extension's in its own `_spec` under its id (`struct.ext.<id>.<what>`). A test checks that every code
  the source raises is in the catalog and every catalog row is raised by a test (§cataloged-codes).

### One log, issues as its entries

The entry is `@molstar/ui`'s `LogEntry` (`plugin.models.log` is its `LogModel`), with the four fields reporting needs
beside it (the `@molstar/ui` additions, packages.md). Why: one entry type for the plugin's log and the UI's views.

```ts
type StructLogEntry = LogEntry & {     // @molstar/ui: id, time, kind ('info' | 'success' | 'warning' | 'error' | 'debug'),
                                       // text, source ('data', 'session', 'ext:anvil', 'engine'), detail (the engine's message)
  code?: string;                        // a specific code
  count?: number;                       // a repeated entry: how many times, `time` the last
  context?: { command?: string; run?: number; open?: number };   // which run or which open it belongs to
  action?: { label: string; command: string; params?: object }; // "Retry", "Show issues"
};
```

- **One log** (`plugin.models.log`), bounded (`config.reporting.log.max`); every kind; the Log is a view of its own,
  opened from History's header and from the status line (a message's click, a failed task's Show), and filters it.
- **A repeated entry is one entry**: the plugin merges an entry with the same code, source and context as one already
  in the same run into it, raising its `count` (`config.reporting.log.mergeRepeats`: `per-run`); so one toast with
  its count.
- **An issue is a log entry tied to an open or a load** (`context.open`): a v5 translation's dropped node, a skipped
  file, a missing asset. `plugin.issues` is the view of the current open's issues (cleared by the next open); a result
  carries its issues too. So the open's "Show issues" and the Log show the same entries.
- **Toasts are a view of the log**: an entry toasts when its kind is at least `config.reporting.toast.minSeverity`
  (warning) or it has an action; the latest shows in the status column for `config.reporting.toast.holdMs` (4 s; errors stay
  until dismissed, the others auto-dismissing with a visible countdown, held while hovered).
- **What the status line says** besides failures: a finished action with its undo ("Undid Hide the water · Redo",
  "Cleared · Undo"); a cancelled run "Cancelled <task>", which is not logged; a failed task's toast has Show, which
  opens the Log at its entry.
- **A command's failure is a toast, never inline** (the author, on Home's "No entry 9XYZ in PDB." under its form: "the errors should appear in the notification area consistently instead", then "also move errors to the notification area"): a failed run's error shows in the status column with its hint
  as the muted detail and its `action`s as buttons (`@molstar/ui`'s `StatusModel.post(text, 'error', { detail,
  actions })`: Retry, Show; a press runs one and dismisses the toast unless the run posts again). The form it came from
  keeps its values and its height. In place stay only a check on typed text before a run (at the field) and a thing's
  lasting failed state (a failed cell, a failed stream: a mark on its row, posted once when it happens;
  visual-language.md B9).
- **Results go to the log** once: a failed run logs its message at error (aborted: not logged); a successful run with a
  message logs it at info.
- `debug` entries are kept only when `config.reporting.log.debug` is on.

### Language

English only in this version; each package keeps its user-facing strings (messages, hints, titles) in one module per
area, so a later translation has one place to look.

### What hosts observe

`plugin.events.log` (each entry), `plugin.events.issue` (each issue), `plugin.events.command` (each run with its
result and duration), `plugin.models.tasks`, `plugin.models.log`, `plugin.issues` (events.md).

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import { filter } from '@molstar/core/reactive';
import type { StructPlugin } from '../api/index.js';

declare const url: string;
declare function myReport(code: string | undefined, message: string): void;

export async function exampleReporting(plugin: StructPlugin) {
  // A host cancels a long load after 10 s.
  const ac = new AbortController();
  setTimeout(() => ac.abort(), 10_000);
  const r = await plugin.commands.run('data.load-url', { url }, { signal: ac.signal });
  if (!r.ok && r.code === 'aborted') console.log('cancelled; nothing changed');
  else if (!r.ok) console.error(r.detail?.code, r.message, r.hint);

  // A host routes errors to its own reporting.
  plugin.events.log.pipe(filter((e) => e.kind === 'error')).subscribe((e) => myReport(e.code, e.text));
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/reporting.ts`.

## Defaults

What reporting draws is the default UI's, in [views.md](views.md): the status column, the one place for results and
failures (the latest message fading after 4 s, held while hovered, errors until dismissed; its actions as buttons, Undo,
Retry, Show; each task past `config.reporting.tasks.showAfterMs` with progress and Cancel), and the Log view, opened from
History's header and from the status line, with its filters and a repeated warning as one entry with its count. History
empty says "Nothing has happened yet." **Mock**: `Viewer/History` (the mock retired: a running task with parts, the Log with problems and a repeat).
**Precedent**: a desktop IDE's status bar with its notifications and output log.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.reporting.tasks.showAfterMs` | 500 | quick runs never flicker | a host's |
| `config.reporting.log.max` | 1,000 entries | bounded memory | a host's |
| `config.reporting.log.debug` | off | debug lines are for developers | on |
| `config.reporting.toast.minSeverity` | warning | info stays in the log | info, error |
| `config.reporting.toast.holdMs` | 4,000 (errors: until dismissed) | read once, then gone | a host's |
| `config.reporting.log.mergeRepeats` | `per-run` | a warning per frame is one fact | `off` (every entry kept) |

## Rejected alternatives

- **Issues apart from the log**: two places for one fact; issues are entries with a context.
- **Toasts as a channel**: a toast nobody can find later; toasts are the log's newest entries.
- **One code system**: classes alone lose the cause; specific codes alone make every host enumerate them.

## Consequences

- commands.md: `StructResult` gains `detail?: { code, … }` on failure; `cancellable` on a definition; links here.
- plugin-context.md: "Cancellation is `cancelled`" becomes the `aborted` class; the tasks and log rows of the ownership
  table name this draft.
- ux-principles.md: `tasks.showAfterMs` is `config.reporting.tasks.showAfterMs`.
- views.md: the status column and the Log view read the log; toasts follow the rules above.
- packages.md (the `@molstar/ui` additions): status tasks with parent and children, and `LogEntry` `code`,
  `context`, `action`, `count`, both slice 2.
- session.md, formats.md: their issue codes are specific codes in the catalog, their issues log entries with an
  `open` context.

## Tensions

- **A bounded log vs a long session's issues**: the current open's issues are kept apart from the bound until the next
  open.

## Self-check

The claim: one log holds every report. Negated: some report must not be in the log (a secret in a URL error). Covered
by security.md's redaction of locations in messages (Errors): a message never carries a location's credentials,
query or fragment.

## In the specs

| Decision | Where |
|---|---|
| Tasks, signals, `aborted` | plugin/reporting › Reporting › Tasks |
| Result classes and specific codes | plugin/reporting › Reporting › Codes |
| One log, issues as entries, toasts as a view | plugin/reporting › Reporting › Log |
| The code catalog | plugin/reporting › Codes (the catalog) |
| English only, strings per area | design-only: a convention until a translation is planned |

## Features

In [features.md](features.md): F-LOG-3 to F-LOG-5.

## Edge cases

In [edge-cases.md](edge-cases.md), Reporting: EC-330 to EC-335.

