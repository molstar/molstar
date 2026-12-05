# Lane HIST-LOG: History, the Log, tasks with parts

**Model**: strong. **Owner**: a fresh agent (CMDS' is cold). **Base**: `struct-viewer`, in the worktree given at launch
(already reset and installed). Branch `struct/hist-log`. Beside you: the lane named at launch.

**Why**: the slicing plan's HIST-LOG row (B, 3): the History panel, the Log and status tasks (reporting.md). The foot's
History tab is a stand-in today (`views.tsx`: `standIn('Nothing done yet.')`). `@molstar/ui` already has
`HistoryView`, `LogView` and `StatusLine` with their models (`packages/ui/src/{history,log,status}/`), and
`Mocks/History` shows the design. [loop.md](../loop.md): v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › History and Log (optional), the status line's lines (~150–175), and its
  Rejected lines on History.
- `.scaffolds/struct/design/reporting.md` › Tasks, progress and cancellation; One log, issues as its entries; Language;
  What hosts observe.
- `.scaffolds/struct/design/packages.md` rows 107–109: the ui gaps assigned to HIST-LOG (status tasks with parent and
  children, `LogEntry`'s `code`/`context`/`action`/`count`, `HistoryView`'s go-to by command, a step's target, the
  large-scene notice).
- The plugin's `models.history`, `history.*` commands (`history.go`), `models.log`, `models.tasks`, and reporting.
- ui's `history/`, `log/`, `status/` and their specs.
- `Mocks/History` (to retire).
- v5's log and task UI (`packages/plugin/ui/src/` the log panel, the task progress) for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **History**: the foot tab runs `HistoryView` over `plugin.models.history`, as views.md says:
   - steps oldest first, Start at the top, the list opened at the current position;
   - each step with its origin icon, target, change and who ran it;
   - undone steps muted, with Redo to; Undo to through `history.go { step }`; Undo and Redo saying what they do;
   - "Too old to undo" and the large-scene notice;
   - empty: "Nothing has happened yet.".

   Proof: a Node model test and jsdom view tests.
2. **The Log**: a view of its own, opened from History's header and from the status line at its problems:
   - every message with its detail and code;
   - the filters (All, Info, Success, Warnings, Errors; Messages and a source each) and a text filter;
   - a repeated warning as one entry with its count;
   - virtual over `plugin.models.log`.

   The ui gaps (packages.md rows 107–109): `LogEntry`'s `code`, `context`, `action` and `count`; `HistoryView`'s go-to
   by command; a step's target. Fill them in ui with tests.

   Proof: tests.
3. **Tasks with parts**: status tasks with a parent and children (reporting.md › Tasks):
   - the status line shows a task's parts and its cancel;
   - a view lists running tasks;
   - every running task cancellable through its command.

   Proof: tests with a task tree from the plugin, cancelled at a child and at the parent.
4. **Retire `Mocks/History`**, adding `Viewer/History` stories: History after work and an undo, the Log with problems
   and a repeat, a running task with parts, empty. **Specs**: the viewer's `_spec` › History and Log; ui's history,
   log and status specs; views.md where it changed.

   Proof: the Storybook's type check and the sections.

**How**:
- Headless first.
- Commands for every action.
- Reuse ui's views, filling their gaps in ui, never a viewer copy.
- Follow the layout rules (`pnpm check:layout`; a labelled button at a `ViewToolbar`'s start is ghost or `sm`).
- Lazy chunks: nothing new in the plugin's minimal spec, and the app's start budget (4,860,000; ~4,852,740 now).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/hist-log`. It touches:
- the viewer's History and Log views (a new `views/history/`, one line in `views.tsx`);
- ui's `history/`, `log/` and `status/`;
- the plugin's reporting and tasks, for a missing argument;
- their tests and specs;
- `Mocks/History` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, the year range to 2026.
- Hot files are never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; each item with its proof; a v5 table (its log and task controls → where now);
checks; the changelog text; what to look at in the pane (do three things, undo two, Undo to the first, open the Log at
a problem, cancel a running task).
