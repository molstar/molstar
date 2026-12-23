/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { lucideEye } from '@molstar/ui/components/icon/lucide/eye';
import { describe, expect, it } from 'vitest';
import { render } from '../../../dom/render.js';
import { LucideIcons } from '../_generated/lucide.js';
import { Glyph } from '../glyph.js';
import { Icon, type IconGlyph, type IconName } from '../icon.js';

describe('Glyph (styles §4.1)', () => {
  it('draws an icon imported by itself as `Icon` draws its name, every icon of the set', () => {
    expect(Glyph({ glyph: lucideEye }).outerHTML).toBe(Icon({ name: 'eye' }).outerHTML);
    for (const [name, markup] of Object.entries(LucideIcons)) {
      const look = { label: name, size: 20, class: 'one' };
      expect(Glyph({ glyph: markup as IconGlyph, ...look }).outerHTML).toBe(
        Icon({ name: name as IconName, ...look }).outerHTML,
      );
    }
  });

  it('stands in JSX, a new element a call', () => {
    const holder = document.createElement('div');
    const off = render(() => <Glyph glyph={lucideEye} label="Shown" />, holder);
    expect(holder.querySelector('svg')!.getAttribute('aria-label')).toBe('Shown');
    off();
    expect(Glyph({ glyph: lucideEye })).not.toBe(Glyph({ glyph: lucideEye }));
  });

  it('keeps only shapes: a script or a handler throws', () => {
    expect(() => Glyph({ glyph: '<script/>' })).toThrow(/<script> is not allowed/);
    expect(() => Glyph({ glyph: '<path d="M0 0" onclick="x"/>' })).toThrow(/"onclick" is not allowed/);
  });
});
