/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { ScaleBar } from '../scale-bar.js';

const meta: Meta = { title: 'Components/Scale bar' };
export default meta;

const metres = (v: number) => (v >= 1000 ? `${v / 1000} km` : `${v} m`);

/**
 * A scale bar: drag the slider to zoom. The line grows and shrinks, the words change only at the next round length, and
 * the box beside it never moves. On a surface it has no edge; over a picture, a soft one of the picture's background;
 * in 80 px of room it is shorter, in 50 px not drawn.
 */
export const ScaleBar_: StoryObj = {
  name: 'Scale bar',
  render: () =>
    story(() => {
      const perPixel = new State<number | undefined>(1);
      return (
        <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-3);">
          <input
            type="range"
            aria-label="Zoom"
            min="-2"
            max="2"
            step="0.01"
            value="0"
            style="width: 320px;"
            onInput={(e: Event) => perPixel.set(10 ** Number((e.target as HTMLInputElement).value))}
          />
          <ThemePair>
            {() => (
              <div class="msui-surface" style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-3);">
                <div style="display: flex; align-items: center; gap: var(--msui-space-2);">
                  <ScaleBar perPixel={perPixel} format={metres} />
                  <span>beside it</span>
                </div>
                <div style="--msui-scale-bar-edge: var(--msui-bg); padding: var(--msui-space-4); background: repeating-linear-gradient(60deg, var(--msui-bg) 0 14px, #6b8fb5 14px 22px, #b5706b 22px 30px);">
                  <ScaleBar perPixel={perPixel} format={metres} />
                </div>
                {(['start', 'center', 'end'] as const).map((align) => (
                  <div style="width: 200px; border: 1px dotted var(--msui-line-strong);">
                    <ScaleBar perPixel={perPixel} format={metres} align={align} maxWidth={200} />
                  </div>
                ))}
                {[80, 50].map((width) => (
                  <div style={`width: ${width}px; min-height: 22px; border: 1px dotted var(--msui-line-strong);`}>
                    <ScaleBar perPixel={perPixel} format={metres} />
                  </div>
                ))}
              </div>
            )}
          </ThemePair>
        </div>
      );
    }),
};
