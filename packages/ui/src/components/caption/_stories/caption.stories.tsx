/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { Caption } from '../caption.js';

const meta: Meta = { title: 'Components/Caption' };
export default meta;

/**
 * A caption names a strip's value: the name muted, the value strong. `Segmented` and `Swatches` draw it from their
 * `label`; alone, it goes over another strip. Narrow, the value wraps under the name whole.
 */
export const Caption_: StoryObj = {
  name: 'Caption',
  render: () =>
    story(() => (
      <ThemePair>
        {() => (
          <div
            class="msui-surface"
            style="display: grid; gap: var(--msui-space-2); width: 240px; padding: var(--msui-space-3);"
          >
            <Caption label="Type" value="Cartoon" />
            <Caption label="Color" value="Secondary structure" />
            <div style="width: 120px;">
              <Caption label="Color theme" value="Secondary structure" />
            </div>
          </div>
        )}
      </ThemePair>
    )),
};
