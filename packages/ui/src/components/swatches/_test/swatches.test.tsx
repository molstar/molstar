/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { showPopovers } from '../../../testing/popovers.js';
import { flush, render } from '../../../dom/index.js';
import { ColorTile, type SwatchOption, Swatches, swatchPaint } from '../swatches.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const themes: SwatchOption<string>[] = [
  { value: 'strand-id', label: 'Strand ID', colors: ['#1b9e77', '#d95f02'] },
  { value: 'element', label: 'Element symbol', colors: ['#909090', '#3050f8'], disabled: 'No grains' },
  { value: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

function setup(value = new State('strand-id'), onChange = vi.fn(), valueLabel?: State<string>) {
  const container = document.createElement('div');
  document.body.append(container);
  render(
    () => <Swatches label="Color" options={themes} value={value} onChange={onChange} valueLabel={valueLabel} />,
    container,
  );
  flush();
  const tiles = [...container.querySelectorAll<HTMLButtonElement>('[role=radio]')];
  const group = container.querySelector('[role=radiogroup]')!;
  const caption = () => group.previousElementSibling!.lastElementChild!.textContent;
  const checked = () => tiles.map((t) => t.getAttribute('aria-checked'));
  return { container, tiles, group, caption, checked, value, onChange };
}

describe('Swatches', () => {
  it('is a radio group named by its caption; tiles named by their labels, painted, tooltips', () => {
    const { tiles, group, caption, checked } = setup();
    expect(document.getElementById(group.getAttribute('aria-labelledby')!)?.textContent).toBe('Color');
    expect(tiles.map((t) => t.getAttribute('aria-label'))).toEqual(['Strand ID', 'Element symbol', 'Uniform']);
    expect(tiles[0].dataset.tip).toBe('Strand ID');
    expect(tiles[1].dataset.tip).toBe('Element symbol: No grains');
    expect(tiles[1].getAttribute('aria-disabled')).toBe('true');
    expect(caption()).toBe('Strand ID');
    expect(checked()).toEqual(['true', 'false', 'false']);
  });

  it('a click picks (not a disabled tile); the arrows skip a disabled tile', () => {
    const { tiles, value, onChange, caption, checked } = setup();
    tiles[1].click();
    expect(value.value).toBe('strand-id');
    tiles[2].click();
    flush();
    expect(value.value).toBe('uniform');
    expect(onChange).toHaveBeenCalledWith('uniform');
    expect(caption()).toBe('Uniform');
    tiles[2].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
    flush();
    expect(value.value).toBe('strand-id');
    expect(checked()).toEqual(['true', 'false', 'false']);
  });

  it('names a value without a shortcut by valueLabel; no tile is picked then', () => {
    const value = new State('hydrophobicity');
    const { caption, checked } = setup(value, vi.fn(), new State('Hydrophobicity'));
    expect(caption()).toBe('Hydrophobicity');
    expect(checked()).toEqual(['false', 'false', 'false']);
  });

  it('paints one color flat, several as a gradient, a single color to set with a dot', () => {
    expect(swatchPaint({ colors: ['#fff'] })).toBe('#fff');
    expect(swatchPaint({ colors: ['#000', '#fff'] })).toBe('linear-gradient(90deg, #000, #fff)');
    expect(swatchPaint({ colors: ['#888'], dot: true })).toMatch(/^radial-gradient\(.*\), #888$/);
    // a theme's categories side by side, never blended into a scale
    expect(swatchPaint({ colors: ['#909090', '#3050f8', '#ff0d0d'], bands: true })).toBe(
      'linear-gradient(90deg, #909090 0% 33.33%, #3050f8 33.33% 66.67%, #ff0d0d 66.67% 100%)',
    );
    expect(swatchPaint({ colors: ['#909090'], bands: true })).toBe('#909090');
  });
});

describe('Swatches: the dot option’s color, set in place', () => {
  const settle = () => new Promise((r) => setTimeout(r, 0));
  let removePopoverStyle: (() => void) | undefined;
  beforeAll(() => {
    removePopoverStyle = showPopovers();
  });
  afterAll(() => removePopoverStyle?.());

  function mountColor(start = 'strand-id') {
    const value = new State(start);
    const color = new State(0x3362b2);
    const onColor = vi.fn((c: number) => color.set(c));
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <div class="msui-surface">
          <Swatches label="Color" options={themes} value={value} color={{ value: color, onChange: onColor }} />
        </div>
      ),
      container,
    );
    flush();
    const tiles = [...container.querySelectorAll<HTMLButtonElement>('[role=radio]')];
    const dialog = () => document.querySelector<HTMLElement>('[role=dialog]');
    return { value, color, onColor, tiles, dialog };
  }

  it('paints the dot tile with the color; only it opens a dialog', () => {
    const { tiles, color } = mountColor();
    expect(tiles[2].getAttribute('aria-haspopup')).toBe('dialog');
    expect(tiles[2].getAttribute('aria-expanded')).toBe('false');
    expect(tiles[0].hasAttribute('aria-haspopup')).toBe(false);
    expect(tiles[2].getAttribute('style')).toMatch(/radial-gradient\(.*\), #3362b2/);
    color.set(0xff0000);
    flush();
    expect(tiles[2].getAttribute('style')).toMatch(/#ff0000/);
  });

  it('the first press picks the option, the second opens the picker from the tile; another tile opens nothing', async () => {
    const { tiles, value, dialog } = mountColor();
    tiles[0].click();
    flush();
    expect(dialog()).toBeNull();
    tiles[2].click();
    flush();
    await settle();
    expect(value.value).toBe('uniform');
    expect(dialog()).toBeNull();
    expect(tiles[2].getAttribute('aria-expanded')).toBe('false');
    tiles[2].click();
    flush();
    await settle();
    expect(tiles[2].getAttribute('aria-expanded')).toBe('true');
    expect(dialog()?.getAttribute('aria-label')).toBe('Uniform');
  });

  it('a color picked in it is told by onChange, and the tile follows', async () => {
    const { tiles, onColor, dialog } = mountColor('uniform');
    tiles[2].click();
    flush();
    await settle();
    dialog()!.querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!.click();
    flush();
    expect(onColor).toHaveBeenCalledWith(0xe5484d);
    expect(tiles[2].getAttribute('style')).toMatch(/#e5484d/);
  });

  it('Escape closes it and the focus goes back to the tile; a press on the picked tile opens it again', async () => {
    const { tiles, dialog } = mountColor('uniform');
    tiles[2].click();
    flush();
    await settle();
    expect(dialog()).not.toBeNull();
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(dialog()).toBeNull();
    expect(document.activeElement).toBe(tiles[2]);
    expect(tiles[2].getAttribute('aria-expanded')).toBe('false');
    tiles[2].click();
    flush();
    await settle();
    expect(dialog()).not.toBeNull();
  });
});

describe('ColorTile', () => {
  const mount = (child: () => unknown) => {
    const container = document.createElement('div');
    document.body.append(container);
    render(child as never, container);
    flush();
    return container;
  };

  it('with onClick is a button that opens a dialog: named, its tooltip, its paint, expanded while open', () => {
    const color = new State<readonly string[]>(['#3362b2']);
    const open = new State(false);
    const onClick = vi.fn();
    const c = mount(() => <ColorTile colors={color} label="Isosurface color" expanded={open} onClick={onClick} />);
    const b = c.querySelector('button')!;
    expect(b.getAttribute('aria-label')).toBe('Isosurface color');
    expect(b.dataset.tip).toBe('Isosurface color');
    expect(b.getAttribute('aria-haspopup')).toBe('dialog');
    expect(b.getAttribute('aria-expanded')).toBe('false');
    expect(b.getAttribute('style')).toContain('--msui-tile-paint: #3362b2');
    b.click();
    expect(onClick).toHaveBeenCalledTimes(1);
    open.set(true);
    color.set(['#000', '#fff']);
    flush();
    expect(b.getAttribute('aria-expanded')).toBe('true');
    expect(b.getAttribute('style')).toContain('linear-gradient(90deg, #000, #fff)');
  });

  it('without onClick is a mark (an image, not a button): it says a state, so a row never hides it', () => {
    const c = mount(() => <ColorTile colors={['#1b9e77']} label="Strand A color" />);
    expect(c.querySelector('button')).toBeNull();
    const mark = c.querySelector('[role=img]')!;
    expect(mark.getAttribute('aria-label')).toBe('Strand A color');
  });

  it('sizes its box by where it sits (a slot) else a control, its tile a small icon (styles §4.1)', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/swatches.module.css.ts'), 'utf8');
    const rule = /\.msui-swatches-colorTile \{[^}]*\}/.exec(css)?.[0] ?? '';
    expect(rule).toContain('width: var(--msui-icon-size, var(--msui-control-height))');
    expect(css).toMatch(/&::?before \{[^}]*width: var\(--msui-icon-sm\)/);
  });
});
