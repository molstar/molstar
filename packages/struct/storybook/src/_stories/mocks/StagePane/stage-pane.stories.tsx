/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: the stage pane (views.md, extensions.md "Stage pane", interaction.md "Highlight channels"), with Model
// Archive's PAE plot and a Ramachandran placeholder as its panes, beside a fake canvas. Deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { onCleanup } from '@molstar/ui/dom';
import { MockFrame, mock } from '../../support/mock-frame.js';
import { createStageMock, type StageMockOptions } from './stage-pane-model.js';
import { FakeCanvas, type PaneDef, PaePane, RamachandranPane, StageWithPane } from './stage-pane-views.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/StagePane' };
export default meta;

interface Setup extends StageMockOptions {
  width?: number;
  height?: number;
  notes: readonly string[];
}

function stagePaneStory(setup: Setup): StoryObj {
  return {
    render: () =>
      mock(() => {
        const m = createStageMock(setup);
        const width = setup.width ?? 1000;
        const height = setup.height ?? 620;
        const panes: PaneDef[] = [
          {
            id: 'pae',
            title: 'Predicted aligned error',
            icon: 'layers',
            when: m.hasModel,
            view: (ctx) => <PaePane mock={m} ctx={ctx} />,
          },
          ...(setup.ramachandran === false
            ? []
            : [
                {
                  id: 'rama',
                  title: 'Ramachandran',
                  icon: 'chart-gantt' as const,
                  when: m.hasModel,
                  view: () => <RamachandranPane />,
                },
              ]),
        ];
        return (
          <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))}>
            <MockFrame plugin={m.plugin} width={`${width}px`} height={`${height}px`} notes={setup.notes}>
              <StageWithPane
                mock={m}
                panes={panes}
                width={width}
                height={height}
                canvas={(box) => <FakeCanvas mock={m} box={box} />}
              />
            </MockFrame>
          </div>
        );
      }),
  };
}

const common = [
  'gap: commands.md names no stage-pane commands; the mock uses stage-pane.open, .show, .close, .dock, .resize (one command per person action, the resize on release).',
  'gap: extensions.md says the person\'s dock side and size are "kept" but not where: the mock keeps them in plain states next to the pane; a plugin model (restored with the session) or viewer state?',
  'gap: highlight.set / highlight.mark / highlight.clear have no argument shapes in commands.md; the mock uses { channel: "preview", target }, { owner: "pae", target }, { channel } and { owner }; a Target\'s address list carries two ranges as "A:5-20, B:3-25".',
  "gap: models.selection (SelectionSummary) holds no target or ranges, so the fake canvas and the strip cannot show the selection from the model alone; the mock remembers the ranges per summary. selection.md's asTarget() would give it.",
  'gap: View<{ view }> in extensions.md does not say what the context holds; the mock gives a pane its dock ("right" | "bottom" | "sheet") and its body size, which a plot needs to size itself.',
  "gap: commands.run is synchronous in the fake; the fetch's busy and failed states are read from a state its handler sets. A real fetch needs a progress/result model for the pane to show.",
];

export const Default: StoryObj = stagePaneStory({
  open: true,
  ramachandran: true,
  notes: [
    'check: hover a cell: both residues light in the fake canvas (one magenta ring: the engine has one highlight mark) and in the sequence strip (an underline: every 2D surface shows the preview channel); the runs strip shows highlight.set only when the cell changes.',
    'check: hover a residue in the canvas or the strip: the plot draws a crosshair at its row and column (one hover target for every 2D surface).',
    'check: drag a box on the plot: both ranges are marked (yellow rings) with the rest of the plot dimmed, the mean error and "Select these residues" / "Clear" appear; the selection is untouched until Select. Escape in the plot clears the mark, Escape elsewhere in the pane closes it.',
    'check: tabs (Segmented) switch the two plots; the toolbar buttons at the canvas corner toggle the pane and show the active plot pressed; "Close structure" turns `when` false: the pane closes and its buttons go.',
    "check: the grip on the pane's edge resizes it live; the canvas keeps its 360 px minimum (the readout above the canvas), the size is committed on release.",
    'check: a click on a cell selects the pair (a command; Restore brings the earlier selection back with selection.previous).',
    "question: the plot's pointer writes the `preview` channel (interaction.md lists previews of commands, presets and snapshots), the hover model belongs to the canvas pointer. Is a plot's crosshair a `preview`, or `marks.pae` (highlight.mark), with `preview` kept for command previews?",
    'question: does a click on a cell overwrite the selection (the mock: yes, as an action, restorable), or only mark? The drag never selects without the button.',
    'question: closing the pane clears its mark (a mark without its plot is a puzzle) but switching tabs keeps it; is that the rule for every stage pane?',
    ...common,
  ],
});

export const Empty: StoryObj = stagePaneStory({
  open: true,
  paeStatus: 'fetchable',
  ramachandran: false,
  notes: [
    'check: no PAE loaded: the pane says so and offers "Fetch PAE (AlphaFold DB)"; the button runs pae.fetch, the pane shows a busy line and then the plot. One plot: no tabs, a title.',
    'question: with a single pane, is a title enough (the mock) or should the pane keep the tabs strip so a second plot arriving does not shift the layout?',
    ...common,
  ],
});

export const FetchFails: StoryObj = stagePaneStory({
  open: true,
  paeStatus: 'fetchable',
  failFirstFetch: true,
  ramachandran: false,
  notes: [
    'check: the first fetch fails: the pane keeps its place and shows the message and the hint with "Try again" (the failure-kept-open form of reporting.md); the second try loads the plot.',
    ...common,
  ],
});

export const SelectionKept: StoryObj = stagePaneStory({
  open: true,
  personSelection: [[9, 19]],
  notes: [
    'check: the person selected A:10-20 first (green). Hovering and dragging on the plot never change it: the runs strip has no selection.set until "Select these residues" or a click on a cell (EC-226).',
    "check: after the plot selects, Restore (selection.previous) brings back the person's selection.",
    "question: when the plot's mark and the selection overlap, the strip shows the ring over the green fill; is that enough, or does the plot need to show the selection too (a second box, outlined)?",
    ...common,
  ],
});

export const DockedBottom: StoryObj = stagePaneStory({
  open: true,
  side: 'bottom',
  notes: [
    'check: docked at the bottom at its height (280 px): the plot sits left with its scale and the mark summary beside it; the dock button moves it back to the right.',
    'gap: a plot in a 280 px pane is about 230 px square; viewerSpec.stagePane.height may want to be larger for a square matrix (extensions.md gives 280).',
    ...common,
  ],
});

export const NarrowMovesToBottom: StoryObj = stagePaneStory({
  open: true,
  width: 640,
  height: 620,
  notes: [
    "check: 640 px wide: a right pane would leave the canvas under 360 px (640 - 280 minimum pane), so the pane docks at the bottom with a line saying why; widen the story (or the browser) and it goes back to the right by itself, the person's choice (right) is kept.",
    'gap: the minimum pane width (280 px here) and minimum canvas height (200 px) are not in the drafts; the mock assumes them.',
    ...common,
  ],
});

export const PhoneSheet: StoryObj = stagePaneStory({
  open: true,
  width: 420,
  height: 640,
  notes: [
    'check: below the compact width the pane is a sheet over the lower part of the stage (no dock button, no resize); close returns to the canvas.',
    'gap: viewerSpec.layout.compactBelowPx is not in the stage pane drafts; the mock assumes 480 px.',
    'question: is a sheet over the canvas (the structure still visible above, the mock) or a full-height sheet right for a plot at phone width?',
    ...common,
  ],
});
