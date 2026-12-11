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

function mountLegend(shownIds: readonly string[] = ['a', 'b', 'c', 'd']) {
  const shown = new State<ReadonlySet<string>>(new Set(shownIds));
  const toggle = vi.fn((id: string) => {
    const next = new Set(shown.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    shown.set(next);
  });
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(() => <Legend title="Kinds" items={Items} shown={shown} toggle={toggle} />, host);
  flush();
  const eyes = [...host.querySelectorAll<HTMLElement>('[data-eye]')];
  // Entries 24 px tall from y = 0 (jsdom lays nothing out).
  eyes.forEach((eye, i) => {
    eye.getBoundingClientRect = () =>
      ({ top: i * 24, bottom: i * 24 + 24, height: 24, left: 150, right: 174, width: 24 }) as DOMRect;
  });
  return { shown, toggle, host, eyes, dispose };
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
