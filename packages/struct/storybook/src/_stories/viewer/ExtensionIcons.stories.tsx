/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The glyphs the extensions bring for the canvas toolbar (viewer › Places, Canvas toolbar): each at the role sizes
// beside the Lucide icons it replaced, so a button's identity is read at a glance.

import { PaeGlyph } from '@molstar/model-archive-extension/struct-viewer';
import { Icon, type IconRef } from '@molstar/ui/components/icon/icon';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { pattern } from '../patterns/support.js';

const meta: Meta = { title: 'Viewer/Extensions/Icons', parameters: { layout: 'padded' } };
export default meta;

const Glyphs: readonly (readonly [string, IconRef, readonly IconRef[]])[] = [
  ['PAE (Model Archive)', PaeGlyph, ['layout-grid', 'panel-right']],
];

const row = 'display: flex; align-items: center; gap: var(--msui-space-3); color: var(--msui-text);';
const cell = 'display: grid; place-items: center; width: 44px; height: 44px;';
const caption = 'width: 160px; font-size: var(--msui-text-xs); color: var(--msui-text-muted);';

export const Toolbar: StoryObj = {
  render: () =>
    pattern(() => (
      <ViewStack>
        {Glyphs.flatMap(([title, glyph, others]) =>
          [12, 16, 20, 36].map((size) => (
            <div style={row}>
              <span style={caption}>{`${title} ${size}px`}</span>
              {[glyph, ...others].map((name) => (
                <span style={cell}>
                  <Icon name={name} size={size} />
                </span>
              ))}
            </div>
          )),
        )}
      </ViewStack>
    )),
};
