/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's tips reach its menus (shell §3.5): a menu opens at the closest `.msui-root` outside the shell, and its
// greyed row's reason shows, beside the menu (context-menu, a greyed row).

import { afterEach, describe, expect, it, vi } from 'vitest';
import { openContextMenu } from '../../components/context-menu/context-menu.js';
import { flush } from '../../dom/index.js';
import { menuRoot } from '../view-helpers.js';
import { type Mounted, microtasks, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  vi.useRealTimers();
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

describe('a menu row’s tip (shell §3.5)', () => {
  it('shows for a menu opened at the app’s root around the shell, beside the menu', async () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 })]);
    await microtasks();
    const shellEl = m.q<HTMLElement>('[data-msui-shell]')!;
    const at = menuRoot(shellEl);
    expect(at).toBe(m.root);
    openContextMenu(at, { x: 10, y: 10 }, [
      { id: 'go', label: 'Go', run: () => {} },
      { id: 'place', label: 'Place here', disabled: 'Nothing is selected to place', run: () => {} },
    ]);
    flush();
    const row = [...m.root.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((r) =>
      r.textContent?.includes('Place here'),
    )!;
    expect(shellEl.contains(row)).toBe(false);
    expect(row.getAttribute('data-tip-side')).toBe('right');
    vi.useFakeTimers();
    row.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    vi.advanceTimersByTime(1000);
    const tips = [...m.root.querySelectorAll<HTMLElement>('[role="tooltip"]')].filter((t) => !t.hidden);
    expect(tips.map((t) => t.textContent)).toEqual(['Nothing is selected to place']);
    expect(tips[0].dataset.side).toBe('right');
  });
});
