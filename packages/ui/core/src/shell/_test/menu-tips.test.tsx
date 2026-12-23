/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's tips reach its menus (shell §3.5): a menu opens at the closest `.msui-root` outside the shell, and what
// has a tip in it shows it.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { openMenu } from '../../components/context-menu/context-menu.js';
import { flush } from '../../dom/index.js';
import { type Mounted, microtasks, mountShell, probeView } from './fixture.js';
import { hover } from '../../testing/gestures.js';

let m: Mounted | undefined;
afterEach(() => {
  vi.useRealTimers();
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

describe('a tip in a menu (shell §3.5)', () => {
  it('shows for a menu opened at the app’s root around the shell', async () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 })]);
    await microtasks();
    const shellEl = m.q<HTMLElement>('[data-msui-shell]')!;
    openMenu(
      { x: 10, y: 10 },
      [
        { id: 'go', label: 'Go', run: () => {} },
        {
          id: 'place',
          label: 'Place here',
          picture: () => (<i data-tip="Its color" data-tip-side="right" />) as never,
          run: () => {},
        },
      ],
      { from: shellEl },
    );
    flush();
    const row = [...m.root.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((r) =>
      r.textContent?.includes('Place here'),
    )!;
    expect(shellEl.contains(row)).toBe(false);
    vi.useFakeTimers();
    hover(row.querySelector('[data-tip]')!);
    vi.advanceTimersByTime(1000);
    const tips = [...m.root.querySelectorAll<HTMLElement>('[role="tooltip"]')].filter((t) => !t.hidden);
    expect(tips.map((t) => t.textContent)).toEqual(['Its color']);
    expect(tips[0].dataset.side).toBe('right');
  });
});
