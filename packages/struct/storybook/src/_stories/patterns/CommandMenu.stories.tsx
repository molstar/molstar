/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Command menu at a group (README.md). A toolbar's labelled button (Preset) opens the command menu filtered to
// its group, centred over the stage as everywhere (a modal over its positioned container).

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { structureNodes } from './data.js';
import { ScenePanel } from './panel.js';
import { PatternScene } from './scene.js';
import { Page, pattern } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Command menu', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'ux-principles 3: a family of commands opens the command menu at its group (Preset → Preset’s commands, Quality its subgroup); Escape on an empty search steps out to every command.',
  'commands §5: the menu is a modal over its positioned container (the stage), centred, the content behind it visible; it never moves with its button.',
  'styles §8.2: the menu’s rows, its head and a command’s own form share one text column (the head’s content start).',
  'styles §4.1: icons in a menu are 12 px in the 16 px slot; a disabled command is greyed with its reason (Membrane).',
  'B5: disabled says why: greyed with its reason, never hidden when it is the expected action.',
];

export const AtAGroup: Story = {
  name: 'At a group',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => {
          let stage: HTMLElement | undefined;
          const el = (
            <div
              data-pattern-stage=""
              data-layout-frame=""
              style="position: relative; display: flex; width: 760px; height: 560px; background: var(--msui-surface-sunken); box-shadow: inset 0 0 0 1px var(--msui-line);"
            >
              <div style="flex: 1; min-width: 0;" />
              <ScenePanel
                scene={new PatternScene(structureNodes(), { open: ['s1', 's1-components'] })}
                height={560}
                inspectorHeight={200}
                stage={() => stage}
                menuOpen
              />
            </div>
          ) as HTMLElement;
          stage = el;
          return el;
        }}
      </Page>
    )),
};
