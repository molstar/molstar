/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: History and Log (views.md, History and Log; reporting.md; plugin-context.md, Commands and undo;
// F-HIST-1 to 5, F-LOG-1 to 5; EC-130 to 135, EC-330 to 335). `@molstar/ui`'s History and Log views over a fake
// document; fake data, no engine. Crude on purpose: deleted when the built view lands.

import { onCleanup } from '@molstar/ui/dom';
import { LogProblems } from '@molstar/ui/log/log-model';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { HistoryMock, type HistoryMockOptions } from './history-mock.js';
import { Panel, Stage } from './history-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/History', parameters: { layout: 'fullscreen' } };
export default meta;

const common = [
  'gap: HistoryView\'s Undo, Redo and the rows\' "Undo to" / "Redo to" call HistoryModel methods, not commands: the commands strip shows only the mock\'s controls and the keys (⌘Z, ⇧⌘Z run history.undo and history.redo). ux-principles.md §3 wants every action a command; commands.md\'s `history` has `undo` and `redo` only, with no step to go to.',
  'gap: commands.run is synchronous in the fake; a step lands after the command returned ok (history.run is async), so the strip says ok before the step shows. A typed async result is not drafted in the fake.',
  'question: is the Log a view of its own, opened by the History header\'s button and by the status line, or a tab inside History (views.md: "History\'s second half or a Log tab")? The mock makes it a view of its own with a button each way; the "Log alone when History is left out" rule holds either way.',
];

function story(options: HistoryMockOptions, notes: readonly string[], width = 340) {
  return mock(() => {
    const m = new HistoryMock(options);
    onCleanup(() => m.dispose());
    if (options.view === 'log' && options.failure) m.log.setFilter(LogProblems);
    return (
      <MockFrame plugin={m.plugin} height="720px" notes={[...notes, ...common]}>
        <Stage mock={m} />
        <Panel mock={m} width={width} />
      </MockFrame>
    );
  });
}

/** The undo list: the position at the latest step, a group with its runs, steps that cannot be undone. */
export const History: StoryObj = {
  render: () =>
    story({}, [
      'check: steps run from Start at the top to the latest at the bottom (the current step, marked in the accent: aria-current); each row has the origin icon, what it did, and "You · 9:14" or "A script", "A linked view" as its description. "Apply the preset Ligand focus" is one step with its runs under it (one undo step).',
      'check: the two steps before the "changed outside the commands" line and the older ones past the five checkpoints kept carry a warning icon: hover for the reason ("Too old to undo: …", "The scene changed outside the commands …"); their "Undo to" is greyed (undo to a step is all or none) and Undo says why when the next step to undo is one of them (EC-131, EC-133).',
      'check: press every control: Undo, Redo, "Undo to <step>" on hover, "Undo every step" on Start. Cmd/Ctrl+Z and Shift+Cmd/Ctrl+Z run the commands. The stage follows (the picture and the controls\' pressed state); nothing in the panel moves but the position.',
      'check: "Show as spacefill" twice in a row makes one step: asking for what is already so is "ok, unchanged" in the strip and no step (ux-principles.md §4). "Hide the water", "Color by element" and "Black background" each add a step and say what they did in a toast (the stage\'s status line), also written to the Log.',
      'check: "Change outside the commands" (a script writing to the engine) makes every step before it unsafe and empties Redo: the rows gain their warning, a warning toast says so (F-HIST-5).',
      'check: "Remove a snapshot" is not a step: the list keeps its own last removal, so History is unchanged and the toast offers Restore for 8 s (the snapshot list edits are not undone, plugin-context.md\'s undo table; the Snapshots mock has the list\'s own Restore step).',
      'gap: views.md and F-HIST-3 say steps newest first; HistoryView lists them oldest first, Start at the top and the position at the bottom (history §4), so the latest step is at the foot and the list opens scrolled there. One of the two moves.',
      'gap: views.md says "undone steps struck through"; HistoryView mutes them after the position instead (see After undo).',
      'gap: views.md\'s "what it targeted and changed" is one label per step ("Hide the water"); the model has no target or change summary (F-HIST-3).',
      'gap: HistoryView has no large-scene notice: models.history.checkpointsOff says it, and F-HIST-4 wants it said once in the status and "History marks where undo now stops"; the mock marks the older steps unsafe but says nothing at the list.',
      'question: the step\'s time reads as a clock time ("You · 9:14:41"); a long session might want "2 min ago". The draft is silent.',
    ]),
};

/** Undo twice: the undone tail after the position, Redo, a new step clearing it. */
export const AfterUndo: StoryObj = {
  name: 'After undo',
  render: () =>
    story({ undo: 2 }, [
      'check: two steps are undone ("Show the ligand as ball & stick" and "Color by secondary structure"): the position moved back, they sit after it muted, each with "Redo to <step>" on hover; Redo and its tooltip name the next one. The picture went back with them (the preset Ligand focus shows).',
      'check: any new step (a mock control) drops the undone tail with no confirmation: undo instead of asking (ux-principles.md §4). Redo greys with "Nothing to redo".',
      'check: "Undo to Color by element" undoes every step after it as one move; "Redo to" puts back up to the one named.',
      'check: undoing past a step that cannot be undone is refused up front, with that step\'s reason, as a warning toast ("Undo to" is greyed there).',
      'gap: undone steps are muted and listed after the position, not struck through as views.md says; the model keeps no "undone, Redo puts it back" marker beyond the order.',
      'question: after an undo the view stays where it was; should a toast say "Undid Hide the water · Redo" as the other results do? The status line has no action for it (commands.md: results offer Undo where it applies).',
    ]),
};

/** The Log: every message, with its detail and its filters. */
export const Log: StoryObj = {
  render: () =>
    story({ view: 'log' }, [
      'check: the log reads oldest first and is kept at the bottom while entries come (press a mock control: its toast is written here). Filters on the toolbar: All, Info, Success, Warnings, Errors; then Messages (no source) and a source each (data, engine, ext:anvil), each named in its tooltip; the text filter beside them (Escape empties it).',
      'check: a row is one line: the kind icon, the text (fading where cut), the detail, source and time as its description; hover a cut row: the side tooltip shows the whole of it. A warning from an extension shows its code as the detail ("struct.ext.anvil.no-membrane").',
      'check: debug lines show under All only, as the reporting.md default (`config.reporting.log.debug`) has it off in a viewer: here one is written to show where it goes.',
      'gap: LogEntry has kind info, success, warning, error, debug and no `code`, `context` or `action` (reporting.md: severity, code, context.open, action "Retry" / "Show issues"). The mock writes the code as the detail; a Retry on a failed entry and "Show issues" for an open have no place.',
      "gap: no filter for an open's issues (F-LOG-5, EC-333: the second open's issues apart from the first's); the source filters are the nearest, and nothing groups by open.",
      'gap: no "Problems" button: the Problems filter is Warnings and Errors pressed together (what the status line sets), as `LogProblems` is.',
      'question: the Log has no per-run grouping (EC-332: "the same warning a hundred times is one entry with a count"); the model keeps one entry per write. Is the count the plugin\'s (one entry with `count`) or the view\'s?',
    ]),
};

/** The Problems: an error's toast opens the Log at the warnings and errors; the failed task's issue with its hint. */
export const Problems: StoryObj = {
  render: () =>
    story({ view: 'log', failure: true }, [
      "check: the Log opened at its problems (Warnings and Errors pressed): the failed load of 1XYZ, its skipped residues and the open's other warnings; the error also stays in the status line until its ✕ (errors never fade) and a press on it opens the Log at the problems from anywhere.",
      'check: a failed run keeps its sentence: the message, then what to do as its muted detail ("Could not load 1XYZ: the PDB has no such entry." "Check the id."), in the status line and in the Log alike. Press All, then Warnings alone, then clear the text filter\'s text: the rows follow and nothing moves above them.',
      'check: press "Load 1XYZ (not found)": the load runs as a task, fails at 70 %, restores its checkpoint (no step in History), the error toast stays and the Log gains the error; History\'s Undo still names the previous step.',
      "check: the error in the status line has Retry (B9: a command's failure is posted there with its hint and its actions): press it: the message goes and the load runs again (a task, then the same failure: the message is back).",
      "gap: the hint is the entry's `detail` (LogEntry has no `hint` or `code`); the code (struct.data.not-found) is no longer shown, the hint took its place.",
      'question: should a failed task also say "Open the Log" in its toast (ux-principles.md §6: "the place to go")? Pressing the pill does it, its tooltip says "Show the problems in the log"; no text of its own.',
    ]),
};

/** A task running: its pill with progress and Cancel, undo blocked while it runs. */
export const ARunningTask: StoryObj = {
  name: 'A running task',
  render: () =>
    story({ load: { id: '4HHB', stepMs: 700 } }, [
      'check: "Loading 4HHB" appears in the status line only after it has run 500 ms (`config.reporting.tasks.showAfterMs`), with its progress and Cancel; quick runs (a mock control) never flicker it.',
      'check: while it runs Undo and Redo are greyed (EC-130: refused with the reason, never queued; the tooltip says "A change is running"), and a second "Load" is disabled; Cancel aborts it: nothing changes (no step, the picture keeps), nothing is logged as an error, only said to a screen reader (EC-330).',
      'check: let it finish: one step "Load 4HHB" and a success toast, also in the Log; "Load 1XYZ (not found)" while idle shows the failure (Problems).',
      "gap: a task has no parent and children in `StatusTask` (reporting.md: a load's download, parse and build as children of one task); the pill shows one flat task.",
      "gap: the Cancel is the task's `abort`; there is no command for it in commands.md, so it is not in the commands strip. The drafts say the status column's Cancel aborts the root task's signal: is that a command or the view's own?",
      'question: a cancelled run says nothing visible (aborted is not logged); should the pill leave a toast "Cancelled loading 4HHB · nothing changed"? A toast is written to the log, which reporting.md forbids for `aborted`.',
    ]),
};
