/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { type SwatchOption, Swatches, swatchPaint } from '../swatches.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const themes: SwatchOption<string>[] = [
  { value: 'chain-id', label: 'Chain ID', colors: ['#1b9e77', '#d95f02'] },
  { value: 'element', label: 'Element symbol', colors: ['#909090', '#3050f8'], disabled: 'No atoms' },
  { value: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

function setup(value = new State('chain-id'), onChange = vi.fn(), valueLabel?: State<string>) {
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
    expect(tiles.map((t) => t.getAttribute('aria-label'))).toEqual(['Chain ID', 'Element symbol', 'Uniform']);
    expect(tiles[0].dataset.tip).toBe('Chain ID');
    expect(tiles[1].dataset.tip).toBe('Element symbol: No atoms');
    expect(tiles[1].getAttribute('aria-disabled')).toBe('true');
    expect(caption()).toBe('Chain ID');
    expect(checked()).toEqual(['true', 'false', 'false']);
  });

  it('a click picks (not a disabled tile); the arrows skip a disabled tile', () => {
    const { tiles, value, onChange, caption, checked } = setup();
    tiles[1].click();
    expect(value.value).toBe('chain-id');
    tiles[2].click();
    flush();
    expect(value.value).toBe('uniform');
    expect(onChange).toHaveBeenCalledWith('uniform');
    expect(caption()).toBe('Uniform');
    tiles[2].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
    flush();
    expect(value.value).toBe('chain-id');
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
  });
});
