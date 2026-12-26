/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Transactions } from '../../../commands/transactions.js';
import { flush, render } from '../../../dom/index.js';
import { ViewRow } from '../../view/row.js';
import { ColorButton } from '../color-button.js';

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});
const settle = async () => {
  for (let i = 0; i < 20; i++) await Promise.resolve();
  flush();
};

describe('a color button (styles §8.5)', () => {
  it('in a row, a pick is one step of its key: shown at once, put back when it fails; no press of it is the row’s, a shortcut goes on', async () => {
    const color = new State(0x112233);
    const steps: { discard: boolean }[] = [];
    let end!: (r: { ok: boolean; message?: string }) => void;
    const send = vi.fn(() => new Promise<{ ok: boolean; message?: string }>((r) => (end = r)));
    const transactions = new Transactions({ endGesture: (_, o) => void steps.push(o) });
    const field = transactions.field({ key: 'cell:1/color', read: color, send });
    const rowPress = vi.fn();
    const rowKey = vi.fn();
    const root = document.createElement('div');
    root.className = 'msui-root';
    document.body.append(root);
    dispose = render(
      () => (
        <div onKeyDown={rowKey}>
          <ViewRow label="Map" onClick={rowPress} trailing={<ColorButton label="Color of Map" {...field} />} />
        </div>
      ),
      root,
    );
    const tile = root.querySelector<HTMLElement>('[aria-label="Color of Map"]')!;
    const paint = () => tile.style.getPropertyValue('--msui-tile-paint');
    const was = paint();
    tile.click();
    await settle();
    expect(tile.getAttribute('aria-expanded')).toBe('true');
    const picker = document.querySelector('[role="dialog"]')!;
    const swatch = picker.querySelectorAll<HTMLElement>('[role="radio"]')[3];
    swatch.click();
    await settle();
    expect(rowPress).not.toHaveBeenCalled();
    expect(send).toHaveBeenCalled();
    expect(paint()).not.toBe(was);
    expect(tile.getAttribute('aria-busy')).toBe('true');
    while (tile.getAttribute('aria-busy')) {
      end({ ok: false, message: 'No such map.' });
      await settle();
    }
    expect([paint(), tile.hasAttribute('data-failed'), tile.getAttribute('data-tip')]).toEqual([
      was,
      true,
      'No such map.',
    ]);
    expect(steps.every((s) => s.discard)).toBe(true);
    // Escape closes it, the focus back on the tile
    picker.querySelector<HTMLElement>('button')!.focus();
    picker
      .querySelector('button')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    await settle();
    expect(document.querySelector('[role="dialog"]')).toBeNull();
    expect(document.activeElement).toBe(tile);
    rowKey.mockClear();
    tile.dispatchEvent(new KeyboardEvent('keydown', { key: 'z', ctrlKey: true, bubbles: true }));
    expect(rowKey).toHaveBeenCalledTimes(1);
  });
});
