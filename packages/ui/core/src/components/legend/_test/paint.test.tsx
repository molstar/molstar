/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { Legend, type LegendItem } from '../legend.js';

// A legend's eyes painted by a drag (legend §1, Paint).

beforeAll(stubPointerCapture);
afterEach(() => {
  document.body.innerHTML = '';
});

const Items: LegendItem[] = [
  { id: 'a', label: 'Alpha', color: '#e1405f' },
  { id: 'b', label: 'Beta', color: '#f2b53a' },
  { id: 'c', label: 'Gamma', color: '#3a8ff2' },
  { id: 'd', label: 'Delta', color: null },
];

function mountLegend(shownIds: readonly string[] = ['a', 'b', 'c', 'd'], many = false) {
  const shown = new State<ReadonlySet<string>>(new Set(shownIds));
  const toggle = vi.fn((id: string) => {
    const next = new Set(shown.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    shown.set(next);
  });
  const setShown = vi.fn((ids: readonly string[], on: boolean) => {
    const next = new Set(shown.value);
    for (const id of ids) {
      if (on) next.add(id);
      else next.delete(id);
    }
    shown.set(next);
  });
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(
    () => <Legend title="Kinds" items={Items} shown={shown} toggle={toggle} setShown={many ? setShown : undefined} />,
    host,
  );
  flush();
  const eyes = [...host.querySelectorAll<HTMLElement>('[data-eye]')];
  // Entries 24 px tall from y = 0 (jsdom lays nothing out).
  eyes.forEach((eye, i) => {
    eye.getBoundingClientRect = () =>
      ({ top: i * 24, bottom: i * 24 + 24, height: 24, left: 150, right: 174, width: 24 }) as DOMRect;
  });
  return { shown, toggle, setShown, host, eyes, dispose };
}

describe('a legend’s eyes (what stands)', () => {
  it('a press on an eye toggles its entry, once', () => {
    const l = mountLegend();
    const eye = l.eyes[1];
    eye.dispatchEvent(pointer('pointerdown', { x: 160, y: 30 }));
    eye.dispatchEvent(pointer('pointerup', { x: 160, y: 30 }));
    eye.dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
    expect(l.toggle).toHaveBeenCalledTimes(1);
    expect([...l.shown.value]).toEqual(['a', 'c', 'd']);
    l.dispose();
  });
});

describe('a legend’s eyes painted by a drag (legend §1, paint §1)', () => {
  it('a drag down the eyes sets each entry crossed to the pressed one’s new value: one toggle an entry that changes, at the release', () => {
    const l = mountLegend(['a', 'b', 'd']);
    const at = (i: number) => ({ x: 160, y: i * 24 + 12 });
    l.eyes[0].dispatchEvent(pointer('pointerdown', at(0)));
    document.dispatchEvent(pointer('pointermove', at(3)));
    expect(l.eyes.map((e) => e.dataset.paint ?? '')).toEqual(['off', 'off', 'off', 'off']);
    expect(l.toggle).not.toHaveBeenCalled();
    document.dispatchEvent(pointer('pointerup', at(3)));
    l.eyes[3].dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    // c was hidden already: not toggled
    expect(l.toggle.mock.calls.map((c) => c[0])).toEqual(['a', 'b', 'd']);
    expect([...l.shown.value]).toEqual([]);
    expect(l.eyes.some((e) => e.hasAttribute('data-paint'))).toBe(false);
    l.dispose();
  });

  it('Escape puts them back', () => {
    const l = mountLegend();
    const at = (i: number) => ({ x: 160, y: i * 24 + 12 });
    l.eyes[1].dispatchEvent(pointer('pointerdown', at(1)));
    document.dispatchEvent(pointer('pointermove', at(2)));
    l.eyes[1].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    document.dispatchEvent(pointer('pointerup', at(2)));
    flush();
    expect(l.toggle).not.toHaveBeenCalled();
    expect(l.eyes.some((e) => e.hasAttribute('data-paint'))).toBe(false);
    l.dispose();
  });
});

describe('a legend’s paint in one step (`setShown`)', () => {
  it('with `setShown`, the drag is one call with every entry crossed; no toggle', () => {
    const l = mountLegend(['a', 'b', 'd'], true);
    const at = (i: number) => ({ x: 160, y: i * 24 + 12 });
    l.eyes[0].dispatchEvent(pointer('pointerdown', at(0)));
    document.dispatchEvent(pointer('pointermove', at(3)));
    document.dispatchEvent(pointer('pointerup', at(3)));
    flush();
    expect(l.setShown).toHaveBeenCalledTimes(1);
    expect(l.setShown).toHaveBeenCalledWith(['a', 'b', 'c', 'd'], false);
    expect(l.toggle).not.toHaveBeenCalled();
    expect([...l.shown.value]).toEqual([]);
    l.dispose();
  });
});
