/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { onCleanup, Show } from '../../dom/index.js';

const meta: Meta = { title: 'Input/Rest' };
export default meta;

/**
 * Nothing opens under a pointer that did not move (input §1). Press Show the bar and keep the pointer still: the bar
 * comes under it, and neither its menu nor a tip opens until the pointer moves. Press Rename: the field takes the focus
 * without its tip; Tab into it shows the tip.
 */
export const Rest: StoryObj = {
  render: () => {
    const bar = new State(false);
    let field: HTMLInputElement | undefined;
    return story(() => (
      <div style={page} ref={(el: HTMLElement) => onCleanup(installTooltips(el))}>
        <Note>Press, and keep the pointer still.</Note>
        <div style="height: 40px;">
          <Show
            when={bar}
            fallback={() => (
              <Button title="Puts a toolbar here" onClick={() => bar.set(true)}>
                Show the bar
              </Button>
            )}
          >
            {() => (
              <Toolbar
                aria-label="Items"
                groups={[
                  {
                    id: 'items',
                    label: 'Items',
                    items: [
                      {
                        id: 'sort',
                        icon: 'list',
                        label: 'Sort',
                        menu: [
                          { id: 'name', label: 'By name', run: () => bar.set(false) },
                          { id: 'date', label: 'By date', run: () => bar.set(false) },
                        ],
                      },
                      { id: 'back', icon: 'x', label: 'Hide the bar', run: () => bar.set(false) },
                    ],
                  },
                ]}
              />
            )}
          </Show>
        </div>
        <div style="display: flex; gap: var(--msui-space-2);">
          <Button onClick={() => field?.focus()}>Rename</Button>
          <input ref={(el: HTMLInputElement) => (field = el)} aria-label="Name" data-tip="The item’s name" />
        </div>
      </div>
    ));
  },
};
