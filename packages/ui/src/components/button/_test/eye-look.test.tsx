/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { Button } from '../button.js';

// An eye (`data-eye`, styles §10, the eye's column): no pressed fill in either state, its icon its look; a toggle that
// is no eye keeps the pressed look.

const sheet = path.resolve(import.meta.dirname, '../_generated/button.module.css.ts');

afterEach(() => {
  document.body.innerHTML = '';
});

describe('an eye’s look', () => {
  it('draws no pressed look, shown (pressed) or hidden; another toggle does', () => {
    const remove = applyGeneratedSheet(sheet);
    try {
      const shown = state(true);
      const host = document.createElement('div');
      document.body.append(host);
      render(
        () => (
          <>
            <Button variant="ghost" size="xs" title="Visibility of Beta" icon="eye" pressed={shown} data-eye="" />
            <Button variant="ghost" size="xs" title="Pin" icon="pin" pressed />
          </>
        ),
        host,
      );
      flush();
      const [eye, pin] = [...host.querySelectorAll('button')];
      // the pressed look's ring (its fill is a custom property jsdom does not resolve: the ring comes with it)
      const ring = (b: Element) => getComputedStyle(b).boxShadow;
      for (const v of [true, false]) {
        shown.set(v);
        flush();
        expect(eye.getAttribute('aria-pressed')).toBe(String(v));
        expect(ring(eye), `shown ${v}`).not.toContain('selected-edge');
      }
      expect(ring(pin)).toContain('selected-edge');
    } finally {
      remove();
    }
  });
});
