/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { beforeEach, describe, expect, it, vi } from 'vitest';
import type { IconGlyph, IconName } from '../../../icons.js';

// Icons by name on a page that did not bring the set (styles §4.1): the modules anew for each test, as such a page has
// them (the test setup imports the set for every other file).

let registerIcons: typeof import('../../../icons.js').registerIcons;
let icon: typeof import('../icon-on-demand.js');
beforeEach(async () => {
  vi.resetModules();
  icon = await import('../icon-on-demand.js');
  ({ registerIcons } = await import('../../../icons.js'));
});

describe('IconOnDemand, on a page without the set', () => {
  it('draws a name’s box at once, its shapes as the set comes; from then on at once', async () => {
    const svg = icon.IconOnDemand({ name: 'eye', size: 20, label: 'Shown' });
    expect([svg.children.length, svg.style.width, svg.getAttribute('aria-label')]).toEqual([0, '20px', 'Shown']);
    await vi.waitFor(() => expect(svg.children.length).toBeGreaterThan(0));
    expect(icon.IconOnDemand({ name: 'eye', size: 20, label: 'Shown' }).outerHTML).toBe(svg.outerHTML);
  });

  it('draws an unknown name as circle-help once it can tell, warned once', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const drawn = [1, 2].map(() => icon.IconOnDemand({ name: 'icon-later-unknown' as IconName }));
    expect(warn).not.toHaveBeenCalled();
    await vi.waitFor(() => expect(drawn[1].children.length).toBeGreaterThan(0));
    expect(drawn[0].innerHTML).toBe(icon.IconOnDemand({ name: 'circle-help' }).innerHTML);
    expect(warn).toHaveBeenCalledTimes(1);
  });

  it('draws a few of its icons registered by name at once; the set, come later, says nothing of them', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const { lucideEye } = await import('../_generated/lucide/eye.js');
    const other: IconGlyph = '<path d="M0 0h1"/>';
    registerIcons({ eye: lucideEye, x: other });
    const early = icon.IconOnDemand({ name: 'eye' }).outerHTML;
    expect(early).toContain('<circle');
    await import('../set.js');
    expect(icon.IconOnDemand({ name: 'eye' }).outerHTML).toBe(early);
    // an app's own glyph under a name of the set stays the app's, and nothing is said
    expect(icon.IconOnDemand({ name: 'x' }).innerHTML).toContain('M0 0h1');
    expect(warn).not.toHaveBeenCalled();
  });

  it('draws the glyph an app registers under a name of the set, whichever came first', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const early = icon.IconOnDemand({ name: 'x' });
    // drawn as a box, registered, then the set comes: the app's too; one it cannot draw keeps no other from it
    const boxes = [icon.IconOnDemand({ name: 'eye-off' }), icon.IconOnDemand({ name: 'eye' })];
    const removeEye = registerIcons({ 'eye-off': '<image href="x"/>', eye: '<path d="M0 0h2"/>' });
    await import('../set.js');
    expect(boxes.map((b) => b.innerHTML)).toEqual(['', expect.stringContaining('M0 0h2')]);
    expect(warn).toHaveBeenCalledTimes(1);
    warn.mockClear();
    removeEye();
    expect(early.innerHTML).not.toContain('M0 0h1');
    const remove = registerIcons({ x: '<path d="M0 0h1"/>' });
    expect(icon.IconOnDemand({ name: 'x' }).innerHTML).toContain('M0 0h1');
    remove();
    expect(icon.IconOnDemand({ name: 'x' }).innerHTML).toBe(early.innerHTML);
    expect(warn).not.toHaveBeenCalled();
  });

  it('a load that failed is warned once, and its icons are drawn when a later one succeeds', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    let fails = true;
    vi.doMock('../set.js', async (original) => {
      if (fails) throw new Error('offline');
      return original();
    });
    try {
      const drawn = [icon.IconOnDemand({ name: 'eye' }), icon.IconOnDemand({ name: 'x' })];
      await vi.waitFor(() => expect(warn).toHaveBeenCalled());
      await new Promise((r) => setTimeout(r));
      expect(warn).toHaveBeenCalledTimes(1);
      expect(drawn.map((d) => d.children.length)).toEqual([0, 0]);
      fails = false;
      vi.doUnmock('../set.js');
      const next = icon.IconOnDemand({ name: 'eye' });
      await vi.waitFor(() => expect(next.children.length).toBeGreaterThan(0));
      expect(drawn[0].innerHTML).toBe(next.innerHTML);
      expect(drawn[1].children.length).toBeGreaterThan(0);
      expect(warn).toHaveBeenCalledTimes(1);
    } finally {
      vi.doUnmock('../set.js');
    }
  });
});
