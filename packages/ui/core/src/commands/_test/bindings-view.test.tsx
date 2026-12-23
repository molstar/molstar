/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { render } from '../../dom/index.js';
import { axeViolations } from '../../testing/axe.js';
import { BindingGroups } from '../bindings-view.js';

// Keys and gestures listed with no command manager (commands §6.6): several ways to do one thing, each with where it works.

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

describe('the bindings alone', () => {
  it('lists every way of a binding, each with where it works', async () => {
    const host = document.createElement('div');
    document.body.append(host);
    dispose = render(
      () => (
        <BindingGroups
          groups={[
            {
              title: 'Move',
              bindings: [
                {
                  action: 'Pan',
                  input: ['Drag'],
                  on: 'on an axis',
                  or: [{ input: ['Shift', 'Wheel'] }, { input: ['Pinch'], on: 'on data' }],
                },
                { action: 'Next', input: ['.'], or: ['Alt', 'N'] },
                { action: 'Back', input: [','], or: [] },
              ],
            },
          ]}
        />
      ),
      host,
    );
    const rows = [...host.querySelectorAll('[aria-label="Move"] dd')];
    const caps = (el: Element) => [...el.children].map((c) => [...c.querySelectorAll('kbd')].map((k) => k.textContent));
    expect(rows.map((r) => r.textContent)).toEqual(['Dragon an axisorShiftWheelorPinchon data', '.orAltN', ',']);
    expect(caps(rows[1])).toEqual([['.'], [], ['Alt', 'N']]);
    expect(await axeViolations(host)).toBe('');
  });
});
