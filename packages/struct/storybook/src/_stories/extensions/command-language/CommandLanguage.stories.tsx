/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the Command language extension (extensions.md, Command language, F-EXT-CMDL-1…3; EC-228, EC-289) in
// the places it fills: the Console as a rail tab (Conditional rail tab), the command menu's `pymol `, `vmd ` and `!`
// rows (Palette prefix), scripts in the drop overlay (Load option). The real shell with its rail; fake data, no engine;
// every action runs a command through `plugin.commands.run`. A reference, not the source of truth.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { onCleanup } from '@molstar/ui/dom';
import { MockFrame, mock } from '../../support/mock-frame.js';
import {
  BindingSiteScript,
  BrokenScript,
  type ConsoleEntry,
  type Dialect,
  FailingScript,
  run,
} from './console-data.js';
import { ConsoleMock, type ConsoleMockOptions } from './console-model.js';
import { type ConsoleShellOptions, ConsoleShell, MockControls } from './console-views.js';

const meta: Meta = { title: 'Extensions/Command language/Mock', parameters: { layout: 'fullscreen' } };
export default meta;

/** What a session typed before (the transcript's fixture): each line's own outcome. */
const entry = (text: string, dialect: Dialect = 'pymol', file?: string): Omit<ConsoleEntry, 'id'> => ({
  ...run(text, dialect),
  ...(file ? { file } : {}),
});

const session = (): Omit<ConsoleEntry, 'id'>[] => [
  entry('fetch 1cbs'),
  entry('as cartoon'),
  entry('show sticks, resn REA'),
  entry('count_atoms resn REA'),
  entry('set cartoon_transparency, 0.5'),
  entry('shw sticks, lig'),
  entry('mol addrep top', 'vmd'),
  entry(BindingSiteScript.text, 'pymol', BindingSiteScript.name),
  { dialect: 'pymol', input: 'zoom resn REA, 5', state: 'running', lines: [] },
];

const history = ['fetch 1cbs', 'as cartoon', 'show sticks, resn REA', 'count_atoms resn REA'];

const common = [
  'place: Conditional rail tab: the Console, a foot tab (terminal) between History and Settings, `when` always true (extensions.md lists the Console there and says "always"); its tooltip "PyMOL and VMD console", its header "Console" (the shell\'s `heading`). The contract has no way to say "always": a `when` that is constant.',
  "gap: the Console's own controls run no command: the dialect switch, Clear the output and Import change the console, not the scene; extensions.md names only `script.run` (the extension adds `script.console`). View state like a fold, or `script.*` commands?",
  'question: Defaults say a conditional tab has "the extension\'s label as its tooltip"; the extension\'s label is "Command language", its tab "PyMOL / VMD console" (its spec: "Console" alone could be a log). The mock keeps the tab\'s.',
];

function story(
  options: ConsoleMockOptions,
  notes: readonly string[],
  shell: ConsoleShellOptions & { controls?: boolean; setup?: (m: ConsoleMock) => void; height?: string } = {},
): StoryObj {
  return {
    render: () =>
      mock(() => {
        const m = new ConsoleMock(options);
        onCleanup(() => m.dispose());
        const view = <ConsoleShell mock={m} options={shell} />;
        // After the shell is made: its opener is connected, so a setup's runs and opens reach it.
        shell.setup?.(m);
        return (
          <MockFrame plugin={m.plugin} notes={[...notes, ...common]} height={shell.height ?? '720px'}>
            {shell.controls ? (
              // The viewer over the mock's own controls (a region's layout only).
              <div style="flex: 1; min-width: 0; display: flex; flex-direction: column;">
                <div style="flex: 1; min-height: 0; display: flex;">{view}</div>
                <MockControls mock={m} />
              </div>
            ) : (
              view
            )}
          </MockFrame>
        );
      }),
  };
}

/** Nothing typed yet: what the console is for, the dialect's examples, the keys. */
export const Empty = story({}, [
  'check: place Conditional rail tab: the Console is open in the right group, docked after the stage (the stage first, then the panel), as the shell does.',
  'check: empty: one muted line (ViewEmpty), then the dialect\'s example lines under "Examples" as options; a press puts the line in the input and nothing runs; PyMOL | VMD swaps the examples and the placeholder.',
  "check: the composer in the view's footer (its hairline and padding over the transcript): the field (TextInput) with Run (an icon button) at its end in one ViewToolbar, the live line a block under it; the field's text on the text column (14), Run's icon ending 18 from the right, nothing left of the column.",
  'check: the live line under the field, a plain row on the text column (one line, fading where cut, the field never moving as it changes), says the keys while the input is empty ("Enter runs", Shift+Enter, Tab, ⌘I, ↑ ↓); Run is greyed, its reason in the tooltip; Clear is greyed ("Nothing to clear").',
  "question: ViewEmpty is one line; the extension's empty text is three sentences (what it is, Undo takes a run back, scripts can be opened). The mock keeps one line: is Undo worth saying there?",
]);

/** A session: entries with their status, dialect, time, what they said; edit and run again; the history. */
export const Transcript = story({ entries: session(), history, draft: 'show sticks, resn REA' }, [
  "check: per entry a row: its status in the slot (a check, an alert, a spinner while running: marks, always shown), the command (an imported script's file name), its dialect, lines and time muted; Edit and run again (pencil) on hover or focus; what it said one level in: what it did, a read's value (scroll-text), warnings, errors with their hints muted.",
  "check: the newest entry is in view at the bottom; Edit puts a line back in the input in its dialect; Enter runs it (script.run in the strip): a new entry and a toast on the stage's status line.",
  'check: with the card closed (Esc), ↑ and ↓ walk the history of lines; a recalled line comes without its card.',
  "ui: no code look for a row's label: the commands are in the text font (`--msui-font-mono` is a token with no class or ViewRow option).",
  'question: rows are one line (B6): a long error or hint fades, whole in the side tooltip. Should a transcript\'s error line wrap (a row kind "whose design asks for it")?',
  "question: a console run also posts a toast (the extension: the viewer says each run); here the transcript says it already. Toasts for the console's runs, or for the menu's only?",
]);

/** Typing a command: its usage, the completions with their swatches; the keys. */
export const Completions = story({ entries: session().slice(0, 3), history, draft: 'color ', active: 1 }, [
  'check: "color " opens the card above the field: the usage ("color color, selection", the argument being typed and what it does), then the colors as options, each with its swatch trailing (data colors); the picked row has the selected fill only.',
  'check: ↑/↓ pick, Tab or Enter take the picked one (the line becomes "color orange, " and the card follows with the selection words), Esc closes it until the next key, ⌘I (Ctrl+I) asks for it again, and on an empty input lists every command.',
  "check: the field and the live line stay put while the card opens and closes: the card grows the composer upward, into the transcript's room.",
  "ui: no completion list anchored to a text field (a listbox over the transcript that keeps the field's focus): Popover is a dialog (it takes the focus, Tab stays in it); drawn in the composer above the field.",
  "ui: no mark for the typed part of a row's label, nor a strong word inside it (the signature's active argument): ViewRow takes a string; the argument is said in the description instead.",
  'ui: TextInput has no key port (Enter, and Escape for a search, only); the mock listens on its element for ↑/↓, Tab, Esc, ⌘I and Shift+Enter.',
]);

/** Scripts that fail: every error before anything runs, and a runtime failure rolled back; the toast; the live line. */
export const AFailedScript = story(
  { entries: [entry('fetch 1cbs')], history },
  [
    'check: the script with two errors failed before anything ran: both said at once ("line 5: `alter`: …", "line 6: no command `shw`", "Did you mean `show`?"), nothing applied.',
    "check: the script that fails while it runs (fetch 9xyz on line 3) is one step, all or nothing (EC-228): its error names the line, a note says the two lines before it were undone; the toast on the stage's status line has Retry and Show (B9), Show opens the Console at its entry.",
    'check: the draft "shw sticks, pocket" says its error in place, in the live line (B9: a check on what is typed stays at the field), one row high like the others.',
    "question: should Enter on a line whose live line is an error run at all (a failed entry and a toast, the extension's way), or keep the line in the input as the command menu keeps a sentence with its error?",
    "ui: the live line's error has no danger tone: a plain ViewRow like the line's other states (one line, fading, its text on the column). ViewError wraps (no fade) and has no trailing column, so the composer would change height as one types.",
  ],
  {
    setup: (m) => {
      m.submit(BrokenScript);
      m.submit(FailingScript);
      m.setDraft('shw sticks, pocket');
    },
  },
);
AFailedScript.name = 'A failed script';

/** The command menu with the extension's prefixes: what Enter will do, the completions, `!`'s dialect. */
export const PalettePrefixes = story(
  { entries: session().slice(0, 4), history },
  [
    'check: place Palette prefix: the command menu opened with "pymol show sticks, resn REA": the first row says what Enter will do ("Show \'resn REA\' as sticks", PyMOL · Enter runs it), then the completions; Enter runs script.run, the menu closes, a toast says what it did.',
    'check: type "vmd mol addrep top"; or "!": with no default dialect it offers "Read ! as PyMOL" and "Read ! as VMD", then its rows are that dialect\'s and its last row offers the other; "?" lists the prefixes (the menu\'s help).',
    'check: a line that does not read ("pymol shw sticks") shows its error row (alert) after the completions and keeps the menu open.',
    'question: does a run from the menu go into the Console\'s transcript too? The extension: no, the status line only; a person who ran "pymol …" may look for it there.',
    "gap: the menu's prefix rows have one line each (label and detail); the Console's card shows the usage of the command being typed, the menu has no place for it.",
  ],
  { menu: 'pymol show sticks, resn REA' },
);
PalettePrefixes.name = 'Palette prefixes';

/** A script dropped on the viewer (the mock's control): it opens in the Console's composer and runs only on Enter. */
export const DropAScript = story(
  { entries: [entry('fetch 1cbs')], history },
  [
    'check: place Load option: the shell\'s drop overlay names the scripts (".pml, .tcl, .vmd open in the Console"); a dropped script (the mock control, or a real .pml dragged on the viewer) opens the Console with its text in the composer; nothing runs until Enter or Run (EC-289, security.md); a toast says where it went.',
    "check: Import (the header's upload) does the same through the host's file dialog (a stand-in: it opens binding-site.pml).",
    'check: several lines: the live line says "Enter will load 1cbs.cif as cbs; …; and 10 more" with its warnings; Run runs the whole script as one step.',
    'check: one composer that grows: a new line (Shift+Enter at the caret, a script dropped or imported, Edit and run again on a script\'s entry) shows the multi-line field in the one-line field\'s place, the focus kept and the caret where it was (after the new line; at the end for a script); a run, Run, Clear or deleting the last new line go back, the focus kept. No label: the field is the composer (aria-label "Command").',
    "check: on several lines the field is still the toolbar's first child and Run stays after it, at the field's last line (its bottom the field's, its icon 18 from the right as on one line); the field grows a line at a time from two to eight, then scrolls; the field's text on the column (14); the transcript's viewport shrinks as it grows, nothing above it moves.",
    "ui: no multi-line text field in `@molstar/ui` (TextInput is one line; the params form's multi-line field is a labelled form row, six lines at least, set on change): the mock takes that field (the bare element) out of its form, no label. Its height is set inline (min 2, max 8 lines, `field-sizing: content`, `rows` as the fallback) over the class's six-line minimum: a `TextInput` with a `multiline` (or a `TextArea`) that grows would make it the library's.",
    'gap: the extension runs a dropped script at once with the files it loads (`openFiles`); the drafts open it in the composer (EC-289). The files it loads (1cbs.cif) have no place in the composer: where are they shown and kept until Enter?',
    'question: the Load option is also "the field in Home\'s forms": Open files\' format select would list "Script (PyMOL, VMD)". Not drawn here (the Home mock); should a script picked there open the Console as a drop does?',
  ],
  { controls: true, setup: (m) => m.openScript(BindingSiteScript.name, BindingSiteScript.text) },
);
DropAScript.name = 'Drop a script';

/** The narrowest docked group (180): the strip, the entries, the composer. */
export const Narrow = story(
  { entries: session(), history, draft: 'show sticks, resn REA' },
  [
    'check: at 180 (the narrowest docked group): the dialect strip keeps both words; commands, facts and output lines fade with the side tooltip; the field and Run keep their columns; the live line fades.',
    'question: phone width (a sheet) is not drawn: there the on-screen keyboard leaves the transcript a few rows. Should the compact Console show the composer and the last entry only?',
  ],
  { size: 180 },
);
