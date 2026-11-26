/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock, ReferenceBanner } from '../../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../../support/real-plugin.js';
import { RealRanStrip } from '../../support/real-stage.js';
import { ShellMock, type ShellMockOptions, type ViewRun, ViewRunsStrip } from './shell-mock.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Shell', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The shell over the real plugin (no canvas: the stage is the mock's own placeholder, the canvas is the viewer's): made
 * when the story renders, something loaded unless the story starts empty, disposed with it.
 */
const shellStory = (
  options: ShellMockOptions,
  notes: readonly string[],
  size: { width?: string; height?: string } = {},
): StoryObj => ({
  render: () =>
    mock(() => {
      const real = new State<RealPlugin | undefined>(undefined);
      const viewRuns = new State<readonly ViewRun[]>([]);
      let gone = false;
      let made: RealPlugin | undefined;
      onCleanup(() => {
        gone = true;
        void made?.dispose();
      });
      void (async () => {
        const r = await createRealPlugin();
        if (gone) return void r.dispose();
        made = r;
        if (!options.empty) {
          await r.loadFixture('1cbs_full.bcif');
          // two real steps, so the Snapshots view lists the plugin's own
          await r.surface.commands.run('snapshot.add', { title: 'Overview' });
          await r.surface.commands.run('snapshot.add', { title: 'The ligand' });
        }
        if (!gone) real.set(r);
      })();
      return (
        <div style="display: grid; align-content: start;">
          <ReferenceBanner />
          <div
            style={`width: ${size.width ?? '100%'}; height: ${size.height ?? '720px'}; display: flex; overflow: hidden; border-bottom: 1px solid var(--msui-line);`}
          >
            <Show when={real} fallback={() => <span style="padding: var(--msui-space-3);">Creating the plugin…</span>}>
              {(r) => <ShellMock real={r} options={options} viewRuns={viewRuns} />}
            </Show>
          </div>
          <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
          <ViewRunsStrip runs={viewRuns} />
          <DesignNotes notes={notes} />
        </div>
      );
    }),
});

/** The docked shell, something loaded: rail (Home, Scene, Selection, Snapshots; History, Settings, Help), corner K. */
export const Desktop = shellStory({ open: 'scene' }, [
  'check: the rail is the right group strip: head Home (the star), then Scene, Selection, Snapshots; foot History, Settings, Help; the theme item under them; the command menu in the corner under Hide.',
  'check: the toolbar (bottom right) folds nothing at this width; a press on the open rail button folds the panel to the rail.',
  "check: the Scene rows are the real plugin's (1CBS loaded from the fixture set, its facts counted by the plugin); the eye runs scene.set-visibility, shown in the commands strip. The shell's own commands (view.*) are in the strip under it: the plugin has none.",
  "gap: the stage is still the mock's own placeholder (the canvas is the viewer's, slice 2); Open and Save run the plugin's session.open and session.save, which need the host's file read and write, so they report a failure here.",
  'gap: the drafted selection bar and trajectory bar are over the stage (other mocks); the shell has no slot for several chrome items sharing the bottom row except the stage corner and chips.',
  'gap: the stage placeholder (StagePlaceholder, hover lines) is not a public export of @molstar/ui; this mock draws its own discs, so no hover label is exercised here.',
  "question: rail clicks (select) are the shell model's own, not plugin commands; views.md says every action is a command. Is `view.open` the command only for non-rail callers (menu, key, extension), and rail presses exempt as view state?",
]);

/** Nothing loaded: the glass mark on the stage, no toolbar, Home open; Load 1CBS runs a command. */
export const Empty = shellStory({ empty: true, open: 'home' }, [
  'check: the stage shows only the glass mark after its wait (700 ms) and nothing on the toolbar (chrome appears with what it acts on).',
  'check: Home is open (viewerSpec.home.atStart) and "Load 1CBS" runs the plugin\'s data.load-url on the fixture; a file dropped on the shell does the same (the mock\'s stand-in for the file read).',
  'check: the rail keeps History, Settings, Help and the command menu with nothing loaded; Scene, Selection and Snapshots are still listed.',
  'question: with nothing loaded should Scene, Selection and Snapshots hide from the rail (the shell has `visible` flags) or stay and show their own empty state? Mock keeps them (a stable rail), views.md is silent.',
]);

/** The stage pane in the rightmost panel's place: Back to the panel, Pop out, its tabs (two plots). */
export const PaneInThePanelsPlace = shellStory({ open: 'scene', pane: 'panel', plots: 2 }, [
  'check: the pane replaces the Scene panel in its place (the rail beside it), never a third column: the canvas keeps its width.',
  'check: two plots give tabs (PAE, Ramachandran) in the pane; Back to the panel (arrow) runs view.open scene; Pop out floats it (view.pop-out); Escape or the close returns to the panel.',
  'check: the toolbar button (layout-grid) shows pressed while the pane is open and closes it (view.close-pane).',
  'gap: the drafts name Pop out and Dock in the title bar but no command; the mock invents view.pop-out and view.dock { view }.',
  "gap: the shell's card frame has no title-bar slot for Back to the panel beside its close; the mock puts it in the view's actions (the header actions), so Back and the close (X) are both there.",
  "gap: the card takes the right column's width (340), not a width of its own; a plot wants more (viewerSpec.export.cardWidthPx is the same gap).",
  'question: tabs of a pane are drawn as a Segmented in the body; the shell has no tab strip for a card. Is a body-level Segmented right, or should a card with several views get the shell tabs a window has?',
]);

/** The stage pane popped out: a window over the canvas, movable and resizable, the canvas live behind it. */
export const PaneFloating = shellStory({ open: 'scene', pane: 'floating', plots: 2 }, [
  'check: floating at viewerSpec.stagePane.floating (420 x 420, top right, 12 px in), over the canvas: drag the header to move it, the right and bottom edges and corner to resize; it stays inside the stage.',
  'check: the panel (Scene) stays in place; Dock (panel-right icon) runs view.dock and the pane returns to the panel place; the window x closes it.',
  'check: popped out and docked again, the box is kept (the shell remembers the last window rectangle this session).',
  'gap: a persisted floating box per pane (viewerSpec.stagePane.floating kept across sessions) is not in the shell; only the session keeps it (`remember`).',
  'gap: the window rectangle is in the main area\'s pixels; the mock measures the stage canvas to set its 12 px inset. The shell offers no corner placement (`corner: "top-right", inset`).',
]);

/** A card in the panel's place (Export is a stand-in here): never floating, Back and close in its title bar. */
export const Card = shellStory({ open: 'scene', card: 'export' }, [
  'check: the card replaces the panel in its place (the rail beside it), full height; Escape or its close returns to Scene.',
  'check: the card is opened by a command (view.open { view: "export" }) from the toolbar.',
  'gap: views.md draws a "Back to the panel" in the card title bar; the shell\'s card frame has a close (X) and Escape but no Back row. The Back is the same as close here.',
  "gap: viewerSpec.export.cardWidthPx (640) asks for a wider card; the shell card takes the right column's width (340). Needs a card width option on the view def.",
]);

/** Compact: under viewerSpec.layout.compactBelowPx wide: a bottom sheet with a tab bar; the stage pane is the sheet. */
export const Compact = shellStory(
  { mode: 'auto', open: 'scene', pane: 'panel', plots: 2 },
  [
    "check: at 390 px the shell is compact (below compactBelowPx, 720 of the viewer's own width): a bottom sheet with the compact tab bar, the command menu in the bar.",
    'check: the toolbar folds to one button on the narrow stage.',
    "check: the stage pane is a card in the panel place, so in compact it is the sheet (the bar's Scene gives Back); the canvas keeps its width and minCanvasPx never squeezes it. A popped-out pane is a window, shown in the sheet too.",
    "gap: the shell has no `sheet.height` option (viewerSpec.layout.sheet.height, min(45 %, 420 px)); the sheet takes the shell's own height rule.",
  ],
  { width: '390px', height: '844px' },
);

/** A landscape phone: short and wide: compact by height too. */
export const LandscapePhone = shellStory(
  { mode: 'compact', open: 'scene' },
  [
    'check: 844 x 390 is wider than compactBelowPx but shorter than compactBelowHeightPx (480): compact too, the canvas keeps the larger side.',
    'gap: the shell has no height rule (compactWidth only) and no side sheet: the mock forces mode "compact", which gives a bottom sheet covering most of a 390 px height. The drafts (views.md, F-SHELL-9, EC-353) need `compactHeight` and a side sheet in the shell.',
  ],
  { width: '844px', height: '390px' },
);

/** Embedded in a host page: the rail starts hidden, the star brings it back. */
export const Embedded = shellStory(
  { mode: 'embedded' },
  [
    'check: embedded by option: the rail and panel start hidden and the star in the corner shows them; windows would open smaller.',
    "question: is embedded set only by option (the shell's rule) or also when the viewer is under some size? views.md lists `viewerSpec.layout.mode` embedded as the host's choice only; mock follows.",
  ],
  { width: '640px', height: '420px' },
);
