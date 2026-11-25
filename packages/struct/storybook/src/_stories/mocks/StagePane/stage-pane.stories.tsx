/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the stage pane (views.md, extensions.md "Stage pane", interaction.md "Highlight channels"), with Model
// Archive's PAE plot and a Ramachandran placeholder as its plots: in the rightmost panel's place, or floating over the
// canvas. Deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { onCleanup } from '@molstar/ui/dom';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { createStageMock, type StageMockOptions } from './stage-pane-model.js';
import { StagePaneMock, type StagePaneMockOptions } from './stage-pane-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/StagePane' };
export default meta;

interface Setup extends StageMockOptions {
  width?: number;
  height?: number;
  start: StagePaneMockOptions['start'];
  notes: readonly string[];
}

function stagePaneStory(setup: Setup): StoryObj {
  return {
    render: () =>
      mock(() => {
        const m = createStageMock(setup);
        const width = setup.width ?? 1000;
        const height = setup.height ?? 620;
        return (
          <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))}>
            <MockFrame plugin={m.plugin} width={`${width}px`} height={`${height}px`} notes={setup.notes}>
              <StagePaneMock
                mock={m}
                ramachandran={setup.ramachandran ?? false}
                options={{ width, height, start: setup.start }}
              />
            </MockFrame>
          </div>
        );
      }),
  };
}

const common = [
  "gap: the shell closes a card or window on Escape before the plot sees it, so Escape closes the pane (which ends the mark) instead of clearing the mark first; the plot's own Escape needs the shell to let a focused view claim the key.",
  'check: the tab strip and the plot sit on the text column; the plot is sized from the width (the body scrolls).',
  'gap: commands.md names no stage-pane commands; the mock uses stage-pane.open, .show, .close, .pop-out, .dock (one command per person action); the shell holds the place (a card, or a window whose rectangle it remembers).',
  'gap: highlight.set / highlight.mark / highlight.clear have no argument shapes in commands.md; the mock uses { channel: "preview", target }, { owner: "pae", target }, { channel } and { owner }; a Target\'s address list carries two ranges as "A:5-20, B:3-25".',
  "gap: models.selection (SelectionSummary) holds no target or ranges, so the fake canvas and the sequence band cannot show the selection from the model alone; the mock remembers the ranges per summary. selection.md's asTarget() would give it.",
  'gap: the shell has no Back in a card (its ✕ and Escape close it); the mock adds a Back to the panel button beside Pop out in the view\'s actions, both running a command. Should the shell\'s card header own Back (views.md, Cards: "Back, ✕ or Escape")?',
  'gap: a card view keeps one title for its life; the mock names it "Plots" with the active plot as its `kind` when there are several, and the plot\'s own name when one. Tabs are a Segmented in the body (the shell draws tabs only for a docked group or a window of several views).',
  'gap: the "kept per pane" choice (docked or floating, the floating box) is the shell\'s remembered window rectangle for this session; nothing yet writes it to the viewer\'s kept state.',
  "gap: commands.run is synchronous in the fake; the fetch's busy and failed states are read from a state its handler sets. A real fetch needs a progress/result model for the pane to show.",
  "gap: the canvas size readout of the first mock is gone (the minimum canvas width is the shell's, not the pane's: the pane never takes a third column); `viewerSpec.stagePane.minCanvasPx` is not needed any more.",
];

export const InThePanelsPlace: StoryObj = stagePaneStory({
  start: 'panel',
  personSelection: [[9, 19]],
  notes: [
    'check: the pane replaces the rightmost panel (Selection) at its width and covers it; Back to the panel (arrow) or the ✕ or Escape returns the panel; the canvas keeps its width, never a third column.',
    'check: hover a cell: both residues light in the fake canvas (one magenta ring: the engine has one highlight mark) and in the sequence band (an underline: every 2D surface shows the preview channel); the commands-run strip shows highlight.set only when the cell changes.',
    'check: hover a residue in the canvas or the band: the plot draws a crosshair at its row and column (one hover target for every 2D surface).',
    'check: drag a box on the plot: both ranges are marked (yellow) with the rest of the plot dimmed; the footer offers "Select these residues" and Clear. The person selected A:10-20 first (green): hovering and dragging never change it until the action runs (EC-226); a click on a cell selects the pair, and Restore (selection.previous) brings the earlier selection back.',
    'check: the toolbar button at the stage corner toggles the pane and shows pressed while open; "Close structure" empties the stage (the glass mark), the pane closes and its button goes. Closing the pane by any way ends its mark and its preview.',
    "question: the plot's pointer writes the `preview` channel (interaction.md lists previews of commands, presets and snapshots), the hover model belongs to the canvas pointer. Is a plot's crosshair a `preview`, or `marks.pae` (highlight.mark), with `preview` kept for command previews?",
    'question: does a click on a cell overwrite the selection (the mock: yes, as an action, restorable), or only mark? The drag never selects without the button.',
    'question: closing the pane clears its mark (a mark without its plot is a puzzle) but switching tabs keeps it; is that the rule for every stage pane?',
    ...common,
  ],
});

export const Floating: StoryObj = stagePaneStory({
  start: 'floating',
  notes: [
    "check: popped out at 420 x 420 at the stage's top right, 12 px in (`viewerSpec.stagePane.floating`); the panel stays; the canvas is live behind it (hover a residue: the crosshair follows; hover the plot: the canvas lights).",
    "check: drag the header to move, the right and bottom edges and the corner to resize; the window stays inside the stage whatever the size of the story (EC-359); Dock (the panel icon) puts it back in the panel's place, ✕ or Escape closes it.",
    'gap: in the 420 x 420 default the plot is about 150 px square once the scale, the strips button and the pair line fit under the header (the rest scrolls); `viewerSpec.stagePane.floating` may want 420 x 480 or a side-by-side layout when wide.',
    "question: a press on the canvas keeps the floating pane open (it is `persistent`); should a floating pane drop behind the canvas's own windows or stay on top until closed?",
    ...common,
  ],
});

export const TwoPlots: StoryObj = stagePaneStory({
  start: 'panel',
  ramachandran: true,
  notes: [
    'check: two plots: the tab strip (Segmented, icons and words) switches PAE and Ramachandran; the title says "Plots" with the active one after it; the stage corner has a button per plot, pressed for the shown one, and pressing the other switches.',
    'check: pop out with a mark drawn: the mark stays; switching tabs keeps it, closing the pane ends it.',
    'question: with a single plot, is a title enough (the Empty story) or should the pane keep the tab strip so a second plot arriving does not shift the layout?',
    ...common,
  ],
});

export const Empty: StoryObj = stagePaneStory({
  start: 'panel',
  paeStatus: 'fetchable',
  notes: [
    'check: no PAE loaded: the pane says so (a view\'s empty form) and offers "Fetch PAE (AlphaFold DB)"; the button runs pae.fetch, the pane shows a busy row and then the plot. One plot: no tabs, the plot\'s own title.',
    ...common,
  ],
});

export const FetchFails: StoryObj = stagePaneStory({
  start: 'panel',
  paeStatus: 'fetchable',
  failFirstFetch: true,
  notes: [
    'check: press Fetch PAE: the busy row, then the first fetch fails: the pane goes back to its Fetch offer (no PAE is still its state) and the error is posted to the stage\'s status line, bottom left ("Could not fetch PAE: AlphaFold DB did not answer.", its hint muted after it, Retry), staying until its ✕ (visual-language.md B9: a command\'s failure goes to the status line, never a line in the pane). Retry (or Fetch again) loads the plot; the message goes.',
    'question: the pane shows the same Fetch offer after a failure as before the first try; should it say that the last try failed (a muted line under the offer), or is the status line enough?',
    ...common,
  ],
});

export const PhoneSheet: StoryObj = stagePaneStory({
  start: 'panel',
  width: 420,
  height: 640,
  notes: [
    "check: below the compact width the pane is the shell's sheet (no Pop out, no resize); the bar's buttons and ✕ return to the canvas.",
    'gap: viewerSpec.layout.compactBelowPx is not in the stage pane drafts; the mock assumes 480 px.',
    'question: is a sheet over the canvas (the structure still visible above) or a full-height sheet right for a plot at phone width? The mock gets whatever the shell gives.',
    ...common,
  ],
});
