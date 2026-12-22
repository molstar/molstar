/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { SwitchRow } from '../switch-row.js';

// A switch row's `onChange` is the row's own, typed `(on: boolean) => void`: the state the press asks for, never the
// element's event handler.

afterEach(() => {
  document.body.innerHTML = '';
});

describe('SwitchRow', () => {
  it('calls onChange with the state a press asks for', () => {
    const on = state(false);
    const asked: boolean[] = [];
    const host = document.createElement('div');
    document.body.append(host);
    render(
      () => (
        <SwitchRow
          label="Compact"
          on={on}
          onChange={(next) => {
            // typed boolean, not `boolean & Event`: it is compared and stored as is
            asked.push(next);
            on.set(next);
          }}
        />
      ),
      host,
    );
    const sw = host.querySelector<HTMLElement>('[role="switch"]')!;
    sw.click();
    flush();
    expect(sw.getAttribute('aria-checked')).toBe('true');
    sw.click();
    flush();
    expect(asked).toEqual([true, false]);
    expect(sw.getAttribute('aria-checked')).toBe('false');
  });
});
