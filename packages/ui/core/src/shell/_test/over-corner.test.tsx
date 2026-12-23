/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An over view as a card at a corner (shell §2.1): at the top right of the content's rectangle clear of the stage's
// chrome, the content outside it neither dimmed nor covered; with no card, the frame covers the content's share and
// dims it.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountOver() {
  m = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('map', { home: 'stage', placements: { card: { at: 'top-right', width: 300, height: '50%' } } }),
      probeView('chart', { home: 'stage' }),
    ],
    { docking: 'over', moves: 'all', sizes: { left: 180 } },
    { main: () => <div role="group" tabIndex={0} aria-label="Scene" data-app-main="" /> },
  );
  m.shell.setArea(760, 380);
  flush();
  return m;
}

const over = (m: Mounted) => m.q<HTMLElement>('[data-over-view]');
const content = (m: Mounted) => m.q<HTMLElement>('[data-app-main]')!.parentElement!;
const px = (el: HTMLElement, v: string) => Number.parseFloat(el.style.getPropertyValue(v));

describe('an over view at a corner', () => {
  it('is its size at the top right of the content’s rectangle clear of the chrome; the content not dimmed', () => {
    const m = mountOver();
    m.shell.setStageChrome({ top: 40, bottom: 20 });
    m.shell.place('map', 'over');
    flush();
    const el = over(m)!;
    expect([el.getAttribute('data-over-view'), el.getAttribute('data-at')]).toEqual(['map', 'top-right']);
    const c = m.shell.contentRect.value;
    // its room is that rectangle, the card its size in it (never past it: `floating-card.browser.ts`)
    expect(['x', 'y', 'w', 'h'].map((v) => px(el, `--msui-over-${v}`))).toEqual([
      c.x,
      c.y + 40,
      c.width,
      c.height - 40 - 20,
    ]);
    const surface = el.firstElementChild as HTMLElement;
    expect(['w', 'h'].map((v) => surface.style.getPropertyValue(`--msui-card-${v}`))).toEqual(['300px', '50%']);
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
    // a window's header: its name and ✕
    expect(el.querySelector('button[aria-label="Close Map"]')).not.toBeNull();
  });

  it('a view with no card covers the content’s share and dims it', () => {
    const m = mountOver();
    m.shell.place('chart', 'over');
    flush();
    const el = over(m)!;
    const c = m.shell.contentRect.value;
    expect(el.hasAttribute('data-at')).toBe(false);
    expect(px(el, '--msui-over-w')).toBe(c.width);
    expect((el.firstElementChild as HTMLElement).style.getPropertyValue('--msui-card-w')).toBe('');
    expect(content(m).hasAttribute('data-dimmed')).toBe(true);
    m.shell.place('map', 'over');
    flush();
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
  });
});
