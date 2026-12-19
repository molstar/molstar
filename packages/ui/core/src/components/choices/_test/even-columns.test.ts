/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { evenColumns } from '../even-columns.js';

const had = Object.getOwnPropertyDescriptor(document, 'fonts');
afterEach(() => {
  if (had) Object.defineProperty(document, 'fonts', had);
  else delete (document as { fonts?: unknown }).fonts;
});

describe('evenColumns (styles §5, strips that wrap)', () => {
  it('measures again when a font finishes loading, and stops when its scope ends', () => {
    const fonts = new EventTarget();
    Object.defineProperty(document, 'fonts', { configurable: true, value: fonts });
    const row = document.createElement('div');
    const button = document.createElement('button');
    const label = document.createElement('span');
    button.append(label);
    row.append(button);
    let width = 40;
    label.getBoundingClientRect = () => ({ width }) as DOMRect;
    const dispose = createRoot((d) => {
      evenColumns(row, [button], '--even');
      return d;
    });
    // jsdom has no ResizeObserver: nothing measured until a font loads
    expect(row.style.getPropertyValue('--even')).toBe('');
    fonts.dispatchEvent(new Event('loadingdone'));
    expect(row.style.getPropertyValue('--even')).toBe('40px');
    // the late font widens the label
    width = 52;
    fonts.dispatchEvent(new Event('loadingdone'));
    expect(row.style.getPropertyValue('--even')).toBe('52px');
    dispose();
    width = 60;
    fonts.dispatchEvent(new Event('loadingdone'));
    expect(row.style.getPropertyValue('--even')).toBe('52px');
  });
});
