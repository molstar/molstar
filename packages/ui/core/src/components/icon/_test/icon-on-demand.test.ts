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
    // another glyph under a name of the set: the set's kept, warned
    expect(icon.IconOnDemand({ name: 'x' }).innerHTML).not.toContain('M0 0h1');
    expect(warn.mock.calls.map((c) => String(c[0]))).toEqual([expect.stringMatching(/"x" is taken/)]);
    // and once more, as an app composed twice
    registerIcons({ eye: lucideEye });
    expect(warn).toHaveBeenCalledTimes(1);
  });
});
