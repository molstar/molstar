/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The places as the viewer builds them (viewer › Places), over the real plugin with a stand-in extension in every one:
// a conditional rail tab, a card, two stage panes (docked, floating, both open), the toolbar's pill and More, three
// overlays in the top-left corner (past the cap of 2), the atom, summary and node menus' rows, a section in Home,
// Selection, Settings, Export, the Canvas card and the inspector, a Scene other row (`support/stand-in.tsx`, shared with
// the Scene stories); its plugin part commands, a label line and the `!` palette prefix. They replaced the
// `Mocks/StagePane` design mock. The plugin reads fixtures only.

import { State } from '@molstar/core/reactive';
import { onCleanup, Show } from '@molstar/ui/dom';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { standInExtension, standInPlaces, standInState } from '../support/stand-in.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Places', parameters: { layout: 'fullscreen' } };
export default meta;

interface PlacesOptions {
  readonly width?: string;
  readonly height?: string;
  /** What runs once 1CBS is loaded: `view.*` commands. */
  readonly then?: readonly (readonly [string, object])[];
}

function placesStory(options: PlacesOptions, notes: readonly string[]): StoryObj {
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        onCleanup(() => {
          gone = true;
          void viewer?.dispose().then(() => made?.dispose());
          if (!viewer) void made?.dispose();
        });
        const host = (
          <div data-real="places" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const stand = standInState();
          const r = await createRealPlugin({
            spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), standInExtension(stand)] }),
          });
          if (gone) return void r.dispose();
          made = r;
          stand.plugin = r.plugin;
          // the stand-in's viewer part, owned by its id (viewer › Composition)
          viewer = await createStructViewer(
            r.plugin,
            host,
            { ...DefaultStructViewerSpec(), extensions: [{ id: 'stand', places: standInPlaces(stand) }] },
            { canvasHost: domCanvasHost },
          );
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await r.loadFixture('1cbs_full.bcif');
          for (const [id, args] of options.then ?? []) {
            await viewer.run(id, args);
            await r.plugin.settle();
          }
        });
        return (
          <div style="display: grid; align-content: start;">
            {host}
            <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
            <DesignNotes notes={notes} />
          </div>
        );
      }),
  };
}

const common = [
  'check: the stand-in in every place: its rail tab (after Export), the pill’s Stand-in block and More’s "Stand-in more", Overlay 1 and 2 at the top left with "1 more", a Stand-in section in Home, Selection, Settings, Export, Canvas settings and a picked node’s inspector.',
  'gesture: right-click an atom: "Stand-in on this atom" after Copy address; the selection’s summary menu: "Stand-in on the selection" before More in Selection; a node’s "…": "Stand-in on this node" last. Each runs `stand.ping` (the strip).',
  'gesture: the command menu, type "!": the stand-in’s prefix rows; hover an atom: "Stand-in line" in the label.',
  'check: Scene: the structure’s row carries the muted "stand-in" part before its eye; its Sequence row’s Add track lists "Stand-in track" (a ruler once added); a representation colored Uniform shows the stand-in’s editor in place of the color choice’s params (Scene’s inspector, the state tree).',
  'check: Scene: open the structure’s Other group: the stand-in’s row (its long label cut, "2 marks", Open, the eye); the `Viewer/Scene` OtherRow stories show it folded, unfolded, busy and open.',
];

/** Every place with the stand-in; its tab open. */
export const EveryPlace = placesStory({ then: [['view.open', { view: 'stand.tab.main' }]] }, common);

/** A stage pane docked in the panel's place: its title alone, Pop out and Back to the panel. */
export const PaneDocked = placesStory({ then: [['view.open', { view: 'stand.pane.plot' }]] }, [
  'check: the pane in the panel’s place, its title alone (one pane), Pop out and Back to the panel in its title bar; the canvas keeps its width.',
  'gesture: Pop out: it floats at the stage’s top right (420 × 480); Dock: back here; Back to the panel: the panel shows.',
]);

/** A stage pane floating over the canvas. */
export const PaneFloating = placesStory(
  {
    then: [
      ['view.open', { view: 'stand.pane.plot' }],
      ['view.pop-out', { pane: 'stand.pane.plot' }],
    ],
  },
  [
    'check: the pane over the canvas at its top right, Dock in its title bar; the canvas live behind it.',
    'gesture: drag it past the stage’s edge: it stays inside (EC-359); resize it: its box is kept for the next Pop out.',
  ],
);

/** Two panes: the strip of their names over the body. */
export const TwoPanes = placesStory(
  {
    then: [
      ['view.open', { view: 'stand.pane.plot' }],
      ['view.open', { view: 'stand.pane.other' }],
    ],
  },
  [
    'check: two open panes: a strip of their names (Stand-in plot | Another plot) over the body, never a second tab strip.',
    'gesture: switch: the other shows, both stay open; Back to the panel closes the shown one.',
  ],
);

/** Narrow: a phone's width; the pane in the sheet, one overlay a corner. */
export const Narrow = placesStory(
  { width: '390px', height: '844px', then: [['view.open', { view: 'stand.pane.plot' }]] },
  [
    'check: the pane in the bottom sheet over the canvas, the structure above it; the top-left corner shows one overlay and "2 more".',
  ],
);
