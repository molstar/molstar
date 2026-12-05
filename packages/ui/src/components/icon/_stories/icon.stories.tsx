/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, story, ThemePair } from '../../../_stories/support.js';
import { LucideIcons } from '../_generated/lucide.js';
import { Icon, type IconGlyph, type IconName } from '../icon.js';
import { MolecularIcons } from '../molecular.js';

const meta: Meta = { title: 'Components/Icon' };
export default meta;

const grid =
  'display: grid; grid-template-columns: repeat(auto-fill, minmax(112px, 1fr)); gap: var(--msui-space-1); padding: var(--msui-space-3);';
const cell =
  'display: flex; flex-direction: column; align-items: center; gap: var(--msui-space-1); padding: var(--msui-space-2); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-md); color: var(--msui-text); background: var(--msui-surface);';
const sizes = 'display: flex; align-items: center; gap: var(--msui-space-2);';
const caption =
  'font-size: var(--msui-text-xs); color: var(--msui-text-muted); text-align: center; word-break: break-all;';
const heading =
  'margin: 0; padding: var(--msui-space-3) var(--msui-space-3) 0; color: var(--msui-text); font-size: var(--msui-text-sm);';

function Gallery(props: { names: readonly IconName[] }) {
  return (
    <div style={grid}>
      {props.names.map((name) => (
        <div style={cell} title={name}>
          <div style={sizes}>
            <Icon name={name} size={16} />
            <Icon name={name} size={24} />
          </div>
          <span style={caption}>{name}</span>
        </div>
      ))}
    </div>
  );
}

export const All: StoryObj = {
  render: () =>
    story(() => (
      <div>
        <h3 style={heading}>Molecular ({Object.keys(MolecularIcons).length})</h3>
        <Gallery names={Object.keys(MolecularIcons) as IconName[]} />
        <h3 style={heading}>Lucide ({Object.keys(LucideIcons).length})</h3>
        <Gallery names={Object.keys(LucideIcons) as IconName[]} />
      </div>
    )),
};

export const Labelled: StoryObj = {
  render: () =>
    story(() => (
      <div style={`${sizes} padding: var(--msui-space-3); color: var(--msui-accent);`}>
        <Icon name="eye" label="Visible" />
        <Icon name="cartoon" size={32} label="Cartoon representation" />
        <span style="color: var(--msui-danger)">
          <Icon name="triangle-alert" size={20} />
        </span>
      </div>
    )),
};

/** The sizes an icon is set at (styles §4.1: a command, an object, a strip of primary choices). */
const SheetSizes = [12, 16, 20] as const;

const SheetGroups: readonly (readonly [string, readonly IconName[]])[] = [
  ['Representation types, as the type strip shows them', ['cartoon', 'ball-and-stick', 'spacefill', 'surface', 'worm']],
  ['Volume types, as the Show as strip shows them', ['surface', 'cloud', 'volume-slice', 'volume']],
  ['Scene tree kinds', ['structure', 'ligand', 'cartoon', 'measure-distance']],
  ['Lucide neighbours', ['layers', 'eye', 'ruler', 'box', 'square', 'circle']],
  ['Molecular', Object.keys(MolecularIcons) as IconName[]],
];

const sheetCell = 'display: grid; place-items: center; width: 40px; height: 24px;';
const sheetRow =
  'display: flex; align-items: center; border-bottom: 1px solid var(--msui-line); min-height: var(--msui-row);';
const sheetSize = 'width: 32px; font-size: var(--msui-text-xs); color: var(--msui-text-muted);';

function Sheet(props: { names: readonly IconName[] }) {
  return (
    <div style="display: grid; width: max-content; max-width: 100%; overflow-x: auto;">
      {SheetSizes.map((size) => (
        <div style={sheetRow}>
          <span style={sheetSize} class="msui-num">
            {size}
          </span>
          {props.names.map((name) => (
            <span style={sheetCell} title={`${name} ${size}px`}>
              <Icon name={name} size={size} />
            </span>
          ))}
        </div>
      ))}
      <div style={sheetRow}>
        <span style={sheetSize} class="msui-num">
          36
        </span>
        {props.names.map((name) => (
          <span style="display: grid; place-items: center; width: 40px; height: 44px;" title={name}>
            <span style="display: block; width: 36px; height: 36px; outline: 1px dashed var(--msui-line); outline-offset: -3px; background: linear-gradient(var(--msui-line), var(--msui-line)) center / 100% 1px no-repeat, linear-gradient(var(--msui-line), var(--msui-line)) center / 1px 100% no-repeat;">
              <Icon name={name} size={36} />
            </span>
          </span>
        ))}
      </div>
      <div style="display: flex; padding-top: var(--msui-space-1);">
        <span style={sheetSize} />
        {props.names.map((name) => (
          <span style="width: 40px; height: 64px; position: relative;">
            <span style="position: absolute; left: 50%; top: 0; transform: rotate(45deg); transform-origin: left top; white-space: nowrap; font-size: var(--msui-text-xs); color: var(--msui-text-muted);">
              {name}
            </span>
          </span>
        ))}
      </div>
    </div>
  );
}

/**
 * A contact sheet for the glyphs' optical size: the molecular glyphs beside Lucide neighbours at the three role sizes
 * (styles §4.1), on rows, in both themes; the 36px row draws Lucide's live area (the grid less its 2-unit padding)
 * dashed, with the centre lines.
 */
export const ContactSheet: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => (
          <div style="display: grid; gap: var(--msui-space-2); align-content: start;">
            <Note>
              Each glyph drawn to Lucide's optical size: about 18 of 24 units for a compact shape, more for a round one.
            </Note>
            {SheetGroups.map(([title, names]) => (
              <div style="display: grid; gap: var(--msui-space-1);">
                <Heading>{title}</Heading>
                <Sheet names={names} />
              </div>
            ))}
          </div>
        )}
      </ThemePair>
    )),
};

/**
 * A glyph of the caller's (an extension's own: a toolbar button carries its identity): inner SVG markup on the 24-unit
 * grid, drawn as `molecular.ts` says, at the role sizes beside Lucide neighbours.
 */
const Sample: IconGlyph =
  '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M12 3v18M3 12h18"/><rect x="6" y="6" width="3" height="3"/><rect x="15" y="15" width="3" height="3"/>';

export const CallersGlyph: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => (
          <div style="display: grid; gap: var(--msui-space-2); align-content: start;">
            <Note>An icon is a name of the set or a glyph: markup that starts with &lt;.</Note>
            {[12, 16, 20, 36].map((size) => (
              <div style={`${sizes} color: var(--msui-text);`}>
                <span style={sheetSize} class="msui-num">
                  {size}
                </span>
                <Icon name={Sample} size={size} />
                <Icon name="layout-grid" size={size} />
                <Icon name="panel-right" size={size} />
              </div>
            ))}
          </div>
        )}
      </ThemePair>
    )),
};
