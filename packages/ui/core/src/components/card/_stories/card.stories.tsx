/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { State } from '@molstar/core/reactive';
import { story, ThemePair } from '../../../_stories/support.js';
import { onCleanup, Show } from '../../../dom/index.js';
import { Button } from '../../button/button.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { type CardAt, FloatingCard } from '../floating-card.js';

const meta: Meta = { title: 'Components/Card' };
export default meta;

const Text =
  'A card lies over what an app shows: a title, a body that wraps and scrolls where the room is short, and a line under it for a step’s buttons.';

/**
 * A card with no shell and no stage around it: at a corner of the box it is in, the rest live, or in the middle, dimmed
 * under it. Fold leaves its title; Close, or Escape with the focus in it, takes it away.
 */
export const Card: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => {
          const at = new State<CardAt | undefined>('top-left');
          const places: CardAt[] = ['top-left', 'top-right', 'bottom-left', 'bottom-right', 'center'];
          return (
            <div
              style="display: grid; gap: var(--msui-space-2); width: 520px;"
              ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
            >
              <div style="display: flex; gap: var(--msui-space-1);">
                {places.map((p) => (
                  <Button size="sm" onClick={() => at.set(p)}>
                    {p}
                  </Button>
                ))}
              </div>
              <div
                role="group"
                aria-label="Content"
                tabIndex={0}
                style="position: relative; height: 260px; border-radius: var(--msui-radius-lg); background: var(--msui-surface-sunken);"
              >
                <Show when={at}>
                  {(p) => (
                    <FloatingCard
                      at={p}
                      title="A step of a story"
                      onClose={() => at.set(undefined)}
                      footer={<Button size="sm" variant="ghost" icon="chevron-right" title="Next" />}
                    >
                      {p.startsWith('bottom') ? Array.from({ length: 6 }, () => Text).join(' ') : Text}
                    </FloatingCard>
                  )}
                </Show>
              </div>
            </div>
          );
        }}
      </ThemePair>
    )),
};
