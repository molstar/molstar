/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s glyphs (`@molstar/struct-plugin`'s `commands/icons.ts`, registered by the preview as the plugin registers
// them): a contact sheet for their optical size, beside Lucide neighbours at the role sizes of ui's styles §4.1. The
// 36 px row draws Lucide's live area (the grid less its 2-unit padding) dashed, with the centre lines.

import { StructIcons } from '@molstar/struct-plugin/commands/icons';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { design } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Icons' };
export default meta;

const Groups: readonly (readonly [string, readonly IconName[]])[] = [
  ['Representation types, as the type strip shows them', ['cartoon', 'ball-and-stick', 'spacefill', 'surface', 'worm']],
  ['Volume types, as the Show as strip shows them', ['surface', 'cloud', 'volume-slice', 'volume']],
  ['Scene tree kinds', ['structure', 'ligand', 'cartoon', 'measure-distance']],
  ['Lucide neighbours', ['layers', 'eye', 'ruler', 'box', 'square', 'circle']],
  ["Struct*'s glyphs", Object.keys(StructIcons) as IconName[]],
];

const cell = 'display: grid; place-items: center; width: 40px; height: 24px;';
const row =
  'display: flex; align-items: center; border-bottom: 1px solid var(--msui-line); min-height: var(--msui-row);';
const size = 'width: 32px; font-size: var(--msui-text-xs); color: var(--msui-text-muted);';
const live =
  'display: block; width: 36px; height: 36px; outline: 1px dashed var(--msui-line); outline-offset: -3px; background: linear-gradient(var(--msui-line), var(--msui-line)) center / 100% 1px no-repeat, linear-gradient(var(--msui-line), var(--msui-line)) center / 1px 100% no-repeat;';

function Sheet(props: { names: readonly IconName[] }) {
  return (
    <div style="display: grid; width: max-content; max-width: 100%; overflow-x: auto;">
      {[12, 16, 20].map((px) => (
        <div style={row}>
          <span style={size} class="msui-num">
            {px}
          </span>
          {props.names.map((name) => (
            <span style={cell} title={`${name} ${px}px`}>
              <Icon name={name} size={px} />
            </span>
          ))}
        </div>
      ))}
      <div style={row}>
        <span style={size} class="msui-num">
          36
        </span>
        {props.names.map((name) => (
          <span style="display: grid; place-items: center; width: 40px; height: 44px;" title={name}>
            <span style={live}>
              <Icon name={name} size={36} />
            </span>
          </span>
        ))}
      </div>
    </div>
  );
}

/** Each glyph drawn to Lucide's optical size: about 18 of 24 units for a compact shape, more for a round one. */
export const ContactSheet: StoryObj = {
  render: () =>
    design(() => (
      <div style="display: grid; gap: var(--msui-space-3); align-content: start;">
        {Groups.map(([title, names]) => (
          <div style="display: grid; gap: var(--msui-space-1);">
            <div style="font-weight: 600;">{title}</div>
            <Sheet names={names} />
          </div>
        ))}
      </div>
    )),
};
