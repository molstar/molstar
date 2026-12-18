/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A framed over view of a size (shell §2.1, An over view of a size): at the top right of the content's rectangle clear
// of the stage's chrome, the content outside it neither dimmed nor covered; without a size, the frame covers the
// content's share and dims it.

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
      probeView('map', { home: 'stage', placements: { overSize: { width: 300, height: '50%' } } }),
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

describe('an over view of a size', () => {
  it('is its size at the top right of the content’s rectangle clear of the chrome; the content not dimmed', () => {
    const m = mountOver();
    m.shell.setStageChrome({ top: 40, bottom: 20 });
    m.shell.place('map', 'over');
    flush();
    const el = over(m)!;
    expect(el.getAttribute('data-over-view')).toBe('map');
    expect(el.hasAttribute('data-over-size')).toBe(true);
    const c = m.shell.contentRect.value;
    const h = c.height - 40 - 20;
    expect(px(el, '--msui-over-w')).toBe(300);
    expect(px(el, '--msui-over-h')).toBe(Math.round(h / 2));
    expect(px(el, '--msui-over-x')).toBe(c.x + c.width - 300);
    expect(px(el, '--msui-over-y')).toBe(c.y + 40);
    // its header and ✕ kept
    expect(el.querySelector('header')?.hidden).not.toBe(true);
    // the content outside it is neither dimmed nor covered
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
    expect(px(el, '--msui-over-w')).toBeLessThan(c.width);
  });

  it('at most the whole rectangle; a view with none covers the content’s share and dims it', () => {
    const m = mountOver();
    m.shell.place('chart', 'over');
    flush();
    const el = over(m)!;
    const c = m.shell.contentRect.value;
    expect(el.hasAttribute('data-over-size')).toBe(false);
    expect(px(el, '--msui-over-w')).toBe(c.width);
    expect(content(m).hasAttribute('data-dimmed')).toBe(true);
    // a narrow content: the sized view no wider than it
    m.shell.place('map', 'over');
    m.shell.setArea(240, 380);
    flush();
    const sized = over(m)!;
    const n = m.shell.contentRect.value;
    expect(px(sized, '--msui-over-w')).toBeLessThanOrEqual(n.width);
    expect(px(sized, '--msui-over-x')).toBeGreaterThanOrEqual(n.x);
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
  });
});
