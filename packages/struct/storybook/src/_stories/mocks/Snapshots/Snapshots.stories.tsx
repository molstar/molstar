/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Snapshots and the Story card (views.md, Snapshots; markdown.md: the dialect, the link table, the host,
// the inline renderers, the audio bar; session.md, Snapshots: steps over the levels; F-SNAP-1 to F-SNAP-9). Fake data,
// a drawn canvas, no engine: a reference of the flow, not the source of truth. Deleted when the built view lands.

import { onCleanup } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { eightSnapshots, unsafeSnapshots } from './snapshots-data.js';
import { type Panel, SnapshotsMock } from './snapshots-model.js';
import { Panel as PanelView, Stage } from './snapshots-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Snapshots', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const common = [
  'gap: the fake `commands.run` takes no origin, so a link\'s run is not told from a click in the commands strip; the mock marks the `link` highlight channel in the mock controls ("link channel") instead. Origin `link` and the `safe` rule (security.md) are what the plugin\'s run would check.',
  'gap: commands.md lists `snapshot.add`, `retake`, `remove`, `restore-removed`, `move`, `rename`, `set-description`, `apply`, `next`, `previous`, `play`, `stop`, `seek`, `set-transition`, `play-transition`: no way to set a key or "show for" (the editor has both). The mock registers `snapshot.set-key` and `snapshot.set-duration` as stand-ins.',
  'question: Add takes "what it includes" (session.md: data, scene, behaviors, sequences, selections, camera): a standing choice in the popover beside Add (the mock) or asked on each Add? The default of the include set is not drafted (the mock: scene and camera).',
  'gap: models.snapshots (plugin-context.md) is a list of steps; the mock keeps the list, the current step, the last removal (for Restore), playing, the transition and the audio in the story. The last removal, `models.audio` and the `link` channel have no typed shape in the fake plugin.',
  'check: the list\'s two views (the author: "two views of the snapshots? compact and expanded that show bigger thumbnail where available"; styles §8.5): the icon-only switch at the toolbar\'s end (a list; a stack of pictures). Compact (default): one line a snapshot, no picture, the slot kept empty so every name starts on one column. Expanded: lg rows, 48 high, the step\'s picture 64 × 44 in the media slot, the name over "#key · first line"; a step without a picture keeps the space, the names stay on one column. Switching moves neither the toolbar nor the editor below; actions on hover, the picked fill, drag and Alt+↑/↓ work in both.',
  "question: the list's view is a per-viewer preference (the mock keeps it in a view state, `listView`): remembered for the person across sessions, never in a session or a snapshot. Where is it persisted (the shell's view state, a config item)?",
];

function story(options: ConstructorParameters<typeof SnapshotsMock>[0], notes: readonly string[], width = 340) {
  return mock(() => {
    const m = new SnapshotsMock(options);
    onCleanup(() => m.dispose());
    return (
      <MockFrame plugin={m.plugin} height="820px" notes={notes}>
        <PanelView mock={m} width={width} />
        <Stage mock={m} />
      </MockFrame>
    );
  });
}

export const Empty: Story = {
  render: () =>
    story({ steps: [] }, [
      'check: no snapshots: "No snapshots. Add the current scene as one." with Add (EC-180); no editor, no playback chrome; Play is disabled with its reason in the tooltip. Press the Story button: the card says there is no story and has a way back (the card is reachable from what the list shows, and the list from the card).',
      'check: Change the scene with the mock controls (Surface, Color, Zoom), then Add: a toast "Added "Snapshot 1" (scene, camera)" in the stage\'s status line (a finished action), the row appears picked with its editor below. Add twice: Play enables from two.',
      ...common,
    ]),
};

export const EightSnapshots: Story = {
  name: 'Eight snapshots',
  render: () =>
    story({ steps: eightSnapshots(), current: 'sn2' }, [
      'check: eight rows: thumbnail (the step\'s own picture), "n. name", "#key · first line of the description"; the picked row is the selected row (no accent edge); click or Enter applies (viewing: no undo step, F-SNAP-2), the canvas moves to the step; the editor below follows.',
      'check: a row\'s actions show on its hover (styles §8.5): Retake snapshot (the camera: replaces the snapshot with the current scene, its picture too; a toast says so) and "…". "…" on a row: Retake snapshot (after the mock controls changed the look: the thumbnail follows, a toast says so), Move up, Move down (disabled at the ends with the reason), Remove. Drag a row by any part of it to reorder (the row dims, a line marks where it lands; a click without a drag still applies), or Alt+↑/↓ on a focused row. Steps 3, 5 and 7 have no picture: in the expanded view their picture\'s space is kept, so every name starts on the same column (the picture is optional).',
      'check: Remove: the row goes, the next one applies if it was the current, "Removed "…" · Restore" floats at the stage\'s corner for 8 s (in place: the person must act on it); Restore puts the step back where it was (snapshot.restore-removed). Only the last removal is kept.',
      'check: Play (toolbar) steps the list at the step\'s "show for" (1.5 s by default, 3 s on "The binding site", 4 s on "Compared with apo") and wraps; the button becomes Pause; applying any step by hand keeps playing from there. The icon beside Add opens what a snapshot includes.',
      "question: Remove is not asked and not undone (F-SNAP-2: the list's edits are saved, not undone), with Restore as the only way back and only for the last removal: the pill lasts 8 s here; the drafts name no time (a config item `config.snapshots.restoreMs`?).",
      'question: Clear (F-SNAP-1: "remove, clear") has no place in the toolbar or the row menu in views.md: the mock leaves it to the command menu. Does the list need a Clear row action?',
      ...common,
    ]),
};

export const Expanded: Story = {
  render: () =>
    story({ steps: eightSnapshots(), current: 'sn2', listView: 'expanded' }, [
      "check: the expanded view (the switch at the toolbar's end, its second segment picked): each row two lines high, the step's picture 64 × 44, readable (the pocket, the ligand, the surface tell steps apart); steps 3, 5 and 7 keep the picture's space empty and their names on the column of the others. Retake a step after changing the look: its picture follows.",
      'check: hover a row: Retake and "…" show, centred on the row; drag a row by its picture or its text to reorder (the line marks where it lands), Alt+↑/↓ on a focused row; switch to compact: the focus stays on the row, the toolbar and the editor do not move.',
      ...common,
    ]),
};

export const Editor: Story = {
  render: () =>
    story({ steps: eightSnapshots(), current: 'sn3' }, [
      'check: the editor under the list: Name, Key, Show for (seconds), Description (Markdown, several lines) and a Preview well rendering the draft as the card will: type in Description and leave the field; the preview and the row\'s "first line" follow. Links in the preview work as in the card (hover lights parts, click runs).',
      'check: Key: type "overview" (taken by step 1): refused inline, after the form ("The key \'overview\' is taken by "Overview". Keys are unique: links name them."), the row keeps its key (EC-181). A new unique key renames the key; links by the old key would break (see the question).',
      'check: the editor\'s header says "n of N"; the title is the frame\'s ("Snapshot"): the snapshot\'s name is in the Name field and the row.',
      'gap: a ShellViewDef title is a string fixed at registration, so the editor cannot be titled by the snapshot\'s name ("Titles say what the thing is now"); it is titled "Snapshot" with its position as the kind.',
      'gap: `Show for` is one number; F-SNAP-3 also wants a delay per list (`config.snapshots.playDelayMs`): nothing in the drafts says where the list\'s delay is edited or how a step goes back to the list\'s (an empty field? a "Use default"?).',
      'check: rename the key of "The binding site" to "site": the links to it in other descriptions follow in the same edit (the link in step 7, `#binding-site`, now says `#site`), and a toast says how many links followed.',
      'check: the preview renders links and never runs them: hover lights nothing, a click does nothing (the Story card runs them).',
      'gap: PD.Text multiline in the params form has no Markdown aid (no preview toggle, no toolbar); the preview is a separate well.',
      ...common,
    ]),
};

export const StoryCardStory: Story = {
  name: 'Story card',
  render: () =>
    story({ steps: eightSnapshots(), current: 'sn2', panel: 'story' as Panel }, [
      'check: the card replaces the panel: the header is the current step\'s title with ✕ (and Escape) back to the list; the step row has the title, its dots (up to 7 steps; with eight, "i / N" opening the titles), previous, play, next (every one a snapshot.* command); the description is `@molstar/ui`\'s Markdown with the host of markdown.md.',
      'check: step 2: hover "the ligand" or "the pocket residues": the part lights on the canvas (a `link` channel, "link channel: lig" in the mock controls), leaving clears it; click "focus the pocket": the camera frames it (focus.set). `[the overview](#overview)` applies the step with that key; the `link` highlight clears when the step changes.',
      'check: step 1: `![](!color-swatch=#…)` inline tiles; step 3: "replay the move" and the transition scrubber under the description (scrub it; it autoplays when the step is applied); a query link ("Everything within 5 Å of REA") highlights on hover and focuses on click; "Listen to the narration" opens the audio bar in the card\'s footer (loading, then 0:00 / 0:24); pause, stop and close it; step on, and it keeps playing; the ✕ of the card closes the player.',
      'check: step 4: `color-palette` by name and by colors; step 5: an archive image (read after a moment, `archive/fold.png`), a remote image refused as a link under its alt text, an inert link ("the heme": muted, "Nothing named `cofactor` in this scene" on hover); step 6: a table, inline code, and a `!cmd=focus.set&target=A:12-40` link; step 7: a web link in a new tab; step 8: "play the story again".',
      "check: the header is the current step's title (`ShellViewDef.heading` as a view following the step), the card's bar under it keeps the position and controls; step on and the header follows.",
      'check: Tab onto a command link: focus lights the part (enter) and leaving it clears (leave), Enter clicks (markdown.md, Keyboard and touch).',
      "gap: `@molstar/ui`'s Markdown runs a host link's enter and leave on the pointer only, no focus and blur, and it never calls a handler for a tap (EC-364): the mock adds focus and blur listeners to the anchors after the render (a MutationObserver over the card), and shows no tap behavior.",
      'gap: `MarkdownHost.link` can only claim a link or leave it: it cannot say "inert" (muted, with a reason on hover: EC-362) or "render as text naming it" (blocked, unknown: EC-284, EC-363). The mock rewrites the source for the second and styles the anchor by hand for the first (opacity on the element; the one hand style here, and the host\'s MutationObserver, are what a `link` state in Markdown would replace).',
      'gap: `StepCard` has no slot for the transition scrubber or the audio bar. The scrubber is a `TimelineRow` as the content of a row under the card and the audio bar a `ViewFooter` row; views.md puts both in the card.',
      "gap: the swatch and palette tiles are the host's own elements (data colors, `--msui-edge`, `--msui-radius-sm`): `@molstar/ui` has no inline swatch or palette component; they would live in `@molstar/struct-viewer`'s renderers.",
      "gap: markdown.md's `viewerSpec.markdown.maxImageHeight` (320 px, click to see whole) and `config.markdown.maxImages`: `@molstar/ui`'s Markdown has no bound on an image's height (the mock does not bound it either).",
      ...common,
    ]),
};

export const UnsafeAndUnknown: Story = {
  name: 'Unsafe and unknown links',
  render: () =>
    story({ steps: unsafeSnapshots(), current: 'u2', panel: 'story' as Panel }, [
      'check: step 2: links that would remove, load, or run what the table does not know are text that names them: "Remove everything (`scene.remove`, not safe for links)", "Open another file (`data.load`, …)", "Show the PAE (`show-pae`)" (an engine extension without a table row), "A command nobody knows (`struct.frobnicate`, not a command)"; nothing runs and the other links work (EC-284, EC-363).',
      'check: "The cofactor" is inert and muted: hover it for "Nothing named `cofactor` in this scene" (EC-362); the engine renderer `![a sparkline…](!sparkline=…)` shows its alt text (EC-365); `<script>` is plain text; "a voice from another site": click it: the audio bar opens as failed with the reason (the player\'s state, in place), the refused run is posted once to the stage\'s status line as an error, staying until its ✕ (B9), and the commands strip shows audio.play refused (EC-366). `#nowhere` applies nothing and the status line says no snapshot has that key (an error: a link\'s run that failed, B9).',
      'check: step 1: the safe links (focus, highlight, `cmd=focus.set`, `#unsafe`) run; the commands strip shows them with their commands.',
      'question: a `#key` naming no snapshot: the drafts read it as `snapshot.apply { key }`, which fails not-found; should the reader mark it inert like an unresolved ref (it knows the list)?',
      'question: a blocked link\'s text names the command and the reason inline ("(`scene.remove`, not safe for links)"): markdown.md says "text naming it"; the reason is the mock\'s.',
      ...common,
    ]),
};

export const Narrow: Story = {
  render: () =>
    story(
      { steps: eightSnapshots(), current: 'sn3' },
      [
        "check: at 260 px (the narrowest docked width is 180: foundations §8.4): row labels and the first line fade, the editor's form puts its labels over its values, the toolbar keeps Add, Include, Play and Story.",
        'check: the Story card (the book button) at this width: the step row, the text and the footer keep their rules; the scrubber and the audio bar stay on one line.',
        ...common,
      ],
      260,
    ),
};
