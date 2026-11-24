/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { Caption } from '../caption.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Caption', () => {
  it('names the control and follows its value; the label carries the id that names the strip', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const value = new State('Cartoon');
    render(() => <Caption label="Type" value={value} id="type-caption" />, container);
    flush();
    const [label, shown] = [...container.firstElementChild!.children] as HTMLElement[];
    expect(label.id).toBe('type-caption');
    expect(label.textContent).toBe('Type');
    expect(shown.textContent).toBe('Cartoon');
    value.set('Spacefill');
    flush();
    expect(shown.textContent).toBe('Spacefill');
  });
});
