/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Views placed on the stage drawn (shell §2.1, Placements): the over view in the content's share inset by the stage's
// edge, the content dimmed under it, its ✕ placing it off, its body kept as it moves between its placements.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import type { ShellOptions } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountPlacements(options: ShellOptions = {}): Mounted {
  m = mountShell([probeView('files', { home: 'left' }), probeView('chart', { home: 'stage' }), probeView('notes')], {
    docking: 'over',
    moves: 'all',
    sizes: { left: 180 },
    ...options,
  });
  m.shell.setArea(760, 380);
  flush();
  return m;
}

const overView = (m: Mounted) => m.q<HTMLElement>('[data-over-view]');
const content = (m: Mounted) => m.q<HTMLElement>('[data-app-main]')!.parentElement!;

describe('the over view', () => {
  it('lies in the content’s share, inset by the stage’s edge; the content dimmed under it', () => {
    const m = mountPlacements();
    expect(overView(m)).toBeNull();
    m.shell.place('chart', 'over');
    flush();
    const el = overView(m)!;
    expect(el.getAttribute('data-over-view')).toBe('chart');
    expect(el.querySelector('[data-probe="chart"]')).not.toBeNull();
    const c = m.shell.contentRect.value;
    expect(el.style.getPropertyValue('--msui-over-x')).toBe(`${c.x}px`);
    expect(el.style.getPropertyValue('--msui-over-w')).toBe(`${c.width}px`);
    expect(content(m).hasAttribute('data-dimmed')).toBe(true);
    // off: gone, the content as it was
    m.shell.place('chart', 'off');
    flush();
    expect(overView(m)).toBeNull();
    expect(content(m).hasAttribute('data-dimmed')).toBe(false);
  });

  it('its ✕ places it off (the person’s)', () => {
    const m = mountPlacements();
    m.shell.place('chart', 'over');
    flush();
    overView(m)!.querySelector<HTMLButtonElement>('button[aria-label="Close Chart"]')!.click();
    flush();
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(overView(m)).toBeNull();
  });

  it('keeps the view’s body as it moves beside, over and back', () => {
    const m = mountPlacements();
    m.shell.place('chart', 'beside', 'right');
    flush();
    const input = m.q<HTMLInputElement>('[data-input="chart"]')!;
    input.value = 'kept';
    m.shell.place('chart', 'over');
    flush();
    expect(overView(m)!.querySelector('[data-input="chart"]')).toBe(input);
    m.shell.place('chart', 'beside', 'left');
    flush();
    expect(m.q<HTMLInputElement>('[data-input="chart"]')).toBe(input);
    expect(input.value).toBe('kept');
    expect(m.probes.chart.mounts).toBe(1);
  });
});
