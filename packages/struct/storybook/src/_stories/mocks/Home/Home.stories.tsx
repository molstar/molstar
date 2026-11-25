/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Home (views.md, Home; formats.md, Opening files and drops, URL parameters; features.md, F-HOME-1 to 3,
// F-LOAD-1 to 4). A reference, not the source of truth: fake data, timers for the waits.
// Deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { HomeMock, type HomeOptions } from './home-model.js';
import { HomeShell } from './home-view.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Home', parameters: { layout: 'fullscreen' } };
export default meta;

const common = [
  'check: MolViewSpec and SeqViewSpec are formats of Open files (in its tooltip) and of Download file and Download (in Format), not wells of their own.',
  "check: Home is the rail's head with the small glass wordmark; under the session line, every load action of the registry is a well titled by the action with its description muted after it: Download structure (open), Open files, Download density, Download file, Load trajectory, Download, then the extensions' (Load Genome 3D (G3D), Zenodo, Remote states), folded. The list is `actionRegistry` in the model (stand-ins for `data.load-*` and the extensions' import entries), not placed by hand; each form is a ParamsForm of the action's params with its one action in the well's footer.",
  "check: Download structure keeps its other params as the form's own groups (Provider ›, Options ›), drawn by ParamsForm; no hand-made sub-fold.",
  'check: no Open or Save buttons (opening is the actions, saving is a file action in the command menu); Clear sits beside the session line only while something is loaded, no confirm (ux-principles §4): a toast with an Undo chip.',
  "check: every action runs a command (strip below): data.load-entry, data.load-files, data.load-volume, data.load-url, ...; a finished action is a toast (the stage's status line); a failed load is posted there too, its hint muted after it and Retry, staying until its ✕ (B9: never inline in the form; the well keeps its height). Only a check on what is typed before anything runs (an empty id) stays in the well.",
  'check: a load a person starts here, while Home is still open, brings Scene up (F-HOME-3); "Open with ?pdb=1cbs" loads with origin url and leaves Home as it is.',
  "gap: the fake plugin has no models for Home: the session summary (F-HOME-1), the format list (`plugin.models.formats`) and the registry of load actions live in the story; models.scene cannot be written by a registered command, so the loaded structures are the mock's own.",
  'gap: commands.run is synchronous in the fake; a real load is long. The mock waits (a task with Cancel past 500 ms), then runs the command and shows its result; Cancel answers `aborted` and nothing is loaded (EC-51).',
  "gap: the params of the actions other than Download structure (density, URL, trajectory, data, G3D, Zenodo, remote states) are the least the drafts imply (F-LOAD-2 to 7, F-SESS-8); their commands are stand-ins that check the first field, and Zenodo's file list and the remote states' list are not drawn.",
  'question: Open files is "a picker and a drop target": a per-element drop target (packages.md, `dom/drop-target`) is "to add"; the mock has only the shell\'s whole-area drop and a line saying so. Its tooltip of readable formats is not drawn (ActionFooter has no title); the formats are in the drop overlay and in the unknown-file error.',
  'question: "an entry already loaded says so and does nothing unless a copy is asked" (F-LOAD-1): how a copy is asked is not drafted; the mock draws no control for it.',
  'gap: not drawn: the annotation offer (F-LOAD-12).',
];

function story(options: HomeOptions, notes: readonly string[], extra: { narrow?: boolean; dragOver?: boolean } = {}) {
  return mock(() => {
    const m = new HomeMock(options);
    return (
      <MockFrame
        plugin={m.plugin}
        height={extra.narrow ? '720px' : '760px'}
        width={extra.narrow ? '380px' : '100%'}
        notes={[...notes, ...common]}
      >
        <HomeShell mock={m} narrow={extra.narrow} dragOver={extra.dragOver} />
      </MockFrame>
    );
  });
}

export const Empty: StoryObj = {
  render: () =>
    story({}, [
      'check: nothing loaded, a first visit: the glass mark on the stage, the session line says what goes here, there is no Clear (it shows only while something is loaded).',
      'check: type 1cbs and press Enter (or Load): the button is busy, past 500 ms a task with Cancel shows in the status line; then a toast and the Scene view. Several ids (1cbs 4hhb) load each; a second load of 1CBS says it is already loaded.',
      'check: Source lists PDB, PDB-IHM, AlphaFold DB, Model Archive and EMDB (F-LOAD-1); Options › holds the assembly and the representation preset (F-LOAD-1, F-LOAD-11). Open a well, a select, a group row: nothing above it moves.',
    ]),
};

export const Loaded: StoryObj = {
  render: () =>
    story(
      {
        loaded: [{ id: 's0', label: '1CBS', atoms: 3624 }],
      },
      [
        'check: the session line is the loaded entry ("1CBS", "3,624 atoms"; several read "N structures", the sum) with Clear beside it.',
        'check: Clear removes everything loaded with a toast and an Undo chip; Undo brings it back; Clear is not there when nothing is loaded.',
      ],
    ),
};

export const DropOverTheShell: StoryObj = {
  name: 'Drop over the shell',
  render: () =>
    story(
      {},
      [
        'check: a drag carrying files dims the whole shell (rail, panel and stage) under a centered card "Drop to open" with the readable formats by category and "A session replaces what is loaded"; it reacts to files only. "Drag over the shell" holds it, "Drop" drops the chosen file; a real file dragged from the desktop works too.',
        'check: drop 1cbs.cif: it loads and Scene opens (a dropped file is a person\'s load); drop sample.g3d: a task "Loading the G3D extension" first (EC-54), then the file; drop 1cbs.cif + notes.txt: 1CBS loads and the unknown file is named in the toast (a warning, the known formats muted after it; EC-55).',
        "gap: the shell's overlay is one label and one line of text; the draft's chips grouped by category (and the extensions of each, collapsed to the categories at phone width) are not what @molstar/ui draws. The mock passes the categories as the line.",
      ],
      { dragOver: true },
    ),
};

export const AFailedLoad: StoryObj = {
  name: 'A failed load',
  render: () =>
    story(
      {
        entry: {
          ids: '9xyz',
          error: { message: 'No entry 9XYZ in PDB.', hint: 'Check the id, or try another source.' },
        },
      },
      [
        'check: a load that fails (EC-51: nothing half-built, no history step) is posted to the stage\'s status line: "No entry 9XYZ in PDB." with its hint muted after it ("Check the id, or try another source.") and Retry; it stays until its ✕ (B9, the author: "the errors should appear in the notification area consistently instead"). The form keeps its ids and source and its height: nothing above or under it moves. 9xyz, xxxx and anything starting with 9 or X is "not found" in this fake.',
        'check: press Retry: the message goes, the load runs again (the button busy, a task past 500 ms) and fails again: the message is back. Change the ids to 1cbs and Retry (or Load): it loads.',
        'check: an empty ids field and Load: "Enter an entry id." stays in the well under the form (a check on what is typed, before anything runs: in place, B9); typing clears it.',
        'check: an unknown file (EC-52): choose "notes.txt" in the controls, then Choose files…: the status line says the file is not read, the known formats muted after it; with Home on show or not, the same one place. With "1cbs.cif + notes.txt", 1CBS loads and the toast names the unknown file (a warning; EC-55).',
        'gap: an empty-id check is a line under the form, not at the field: `ParamsForm` has no field error (aria-invalid and a message under the field), so the form grows a line for it.',
        "gap: the readable formats are only in the drop overlay and in this error's detail, one long line that fades where the status line cuts it (the Log has it whole); the draft puts them in Open files' tooltip, which @molstar/ui's ActionFooter cannot carry (no title). The draft only says \"listing the known formats\"; a list or a link to Help is not drafted.",
      ],
    ),
};

export const Narrow: StoryObj = {
  render: () =>
    story(
      {},
      [
        'check: below viewerSpec.layout.compactBelowPx the shell is a sheet at the touch density; Home keeps its parts, the first well (Download structure) open, the others folded; nothing overflows at 380 px.',
        "gap: no width is drafted below which the layout switches here (the shell's viewerSpec.layout.compactBelowPx, 720, is the viewer's); the mock takes it as a prop.",
      ],
      { narrow: true },
    ),
};
