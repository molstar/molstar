/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Panel (README.md). A docked view: a toolbar, a tree, an inspector under it in the same fill view.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { longScene, structureNodes } from './data.js';
import { ScenePanel } from './panel.js';
import { PatternScene } from './scene.js';
import { NarrowWidth, Page, pattern } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Panel', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'styles §8.4: header → the toolbar for the whole view → the content; one scroll per frame, never a scroll in a scroll.',
  'shell §3.1: a fill view holding frames (the tree over the inspector) pads nothing; each frame pads once and scrolls to the view’s edge, its scrollbar in the side padding.',
  'styles §8.2: text on one column (view pad 6 + inner 8 = 14): the title, the toolbar’s first icon, the rows’ icons, the inspector’s title.',
  'styles §8.2: trailing controls end on one column (18 from the edge): the header ✕’s icon, the toolbar’s last icon, the rows’ “…”, the inspector’s eye.',
  'styles §8.2: a labelled button at a toolbar’s start and a search field are the toolbar’s own children (never wrapped): their box at the block edge, the icon or text on the column.',
  'styles §8.5: actions on hover (the eye, “…”); a state always shows (the eye of a hidden row: rowState; the palette mark: not a button).',
  'tree §2: a row that opens has its chevron in the slot, a leaf its kind icon; Loading… is a busy line, Show all (N) a row like the others (B6).',
  'styles §8.3: the title 14 strong; the kind sm muted, dropped under 240 px before the title fades.',
  'styles §8.4: a view works at 280 (new group) and down to 180 (the least): labels never cut, names fade.',
  'styles §6: the popover from the toolbar’s gear covers its column (the panel).',
];

const scene = (o: ConstructorParameters<typeof PatternScene>[1]) => new PatternScene(structureNodes(), o);
const open = ['s1', 's1-components', 's1-polymer', 's1-ligand', 's1-ions', 's1-entities'];

export const NothingPicked: Story = {
  name: 'Nothing picked',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <ScenePanel
            height={800}
            scene={scene({ open: ['s1', 's1-components', 's1-ions', 's1-entities'], hidden: ['s1-water'] })}
          />
        )}
      </Page>
    )),
};

export const NodePicked: Story = {
  name: 'A node picked',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => <ScenePanel scene={scene({ open, hidden: ['s1-water'], picked: 's1-polymer-cartoon' })} />}
      </Page>
    )),
};

export const LongTree: Story = {
  name: 'A long tree',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <ScenePanel
            height={560}
            inspectorHeight={240}
            scene={
              new PatternScene(longScene(), {
                open: ['s1', 's2', 's3', 's4', 's5', 's6', 's1-components', 's2-components', 's3-components'],
                picked: 's2',
              })
            }
          />
        )}
      </Page>
    )),
};

export const Narrow: Story = {
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <ScenePanel width={NarrowWidth} scene={scene({ open, hidden: ['s1-water'], picked: 's1-polymer-cartoon' })} />
        )}
      </Page>
    )),
};

export const SearchAndOptions: Story = {
  name: 'Search and options',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <>
            <ScenePanel scene={scene({ open })} searching />
            <ScenePanel scene={scene({ open })} optionsOpen />
          </>
        )}
      </Page>
    )),
};
