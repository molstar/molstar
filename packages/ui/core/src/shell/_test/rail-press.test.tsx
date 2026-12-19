/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A rail press leaves no hover shade until the pointer leaves (shell §3.2): the press that folds the column shows the
// button closed under the pointer, not a step from the selected shade.

import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { jsdomSheetText } from '../../testing/sheet.js';
import { classes } from '../_generated/shell.module.css.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

describe('a rail press (shell §3.2)', () => {
  it('folds the column with no hover shade until the pointer leaves, and enters anew with it', () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 })]);
    m.shell.show('home');
    flush();
    const button = m.q<HTMLElement>('nav [data-ref="home"]')!;
    expect(button.getAttribute('aria-selected')).toBe('true');
    button.dispatchEvent(new PointerEvent('pointerenter'));
    button.click();
    flush();
    // folded: not selected, and no hover while the pointer stays
    expect(button.getAttribute('aria-selected')).toBe('false');
    expect(button.hasAttribute('data-pressed')).toBe(true);
    button.dispatchEvent(new PointerEvent('pointerleave'));
    expect(button.hasAttribute('data-pressed')).toBe(false);
    // a press by the keyboard while the pointer is elsewhere: the pointer coming over it has its hover
    button.click();
    flush();
    button.dispatchEvent(new PointerEvent('pointerenter'));
    expect(button.hasAttribute('data-pressed')).toBe(false);
  });

  it('the hover shade is drawn only on a button not just pressed', () => {
    const css = jsdomSheetText(path.resolve(import.meta.dirname, '..', '_generated', 'shell.module.css.ts'));
    const hover = [...css.matchAll(/([^{}]*):hover([^{}]*)\{([^}]*)\}/g)].filter(
      (r) => r[1].includes(`.${classes.railButton}`) && r[3].includes('--msui-control-hover'),
    );
    expect(hover.length).toBeGreaterThan(0);
    for (const r of hover) expect(r[2]).toContain(':not([data-pressed])');
  });
});
