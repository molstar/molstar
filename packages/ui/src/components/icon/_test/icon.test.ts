/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { LucideIcons } from '../_generated/lucide.js';
import { Icon, type IconName } from '../icon.js';
import { MolecularIcons } from '../molecular.js';

const SVG_NS = 'http://www.w3.org/2000/svg';

describe('Icon', () => {
  it('renders an SVG in the SVG namespace with children', () => {
    const svg = Icon({ name: 'house' });
    expect(svg.namespaceURI).toBe(SVG_NS);
    expect(svg.localName).toBe('svg');
    expect(svg.getAttribute('viewBox')).toBe('0 0 24 24');
    expect(svg.getAttribute('stroke')).toBe('currentColor');
    expect(svg.getAttribute('fill')).toBe('none');
    expect(svg.children.length).toBeGreaterThan(0);
    for (const child of Array.from(svg.children)) expect(child.namespaceURI).toBe(SVG_NS);
  });

  it('renders every icon', () => {
    for (const name of [...Object.keys(LucideIcons), ...Object.keys(MolecularIcons)] as IconName[]) {
      expect(Icon({ name }).children.length).toBeGreaterThan(0);
    }
  });

  it('has no name clashes between Lucide and molecular icons', () => {
    const lucide = new Set(Object.keys(LucideIcons));
    for (const name of Object.keys(MolecularIcons)) expect(lucide.has(name)).toBe(false);
  });

  it('takes its size from its context unless given one; applies a class', () => {
    const def = Icon({ name: 'x' });
    expect(def.getAttribute('width')).toBeNull();
    expect(def.style.width).toBe('');
    const big = Icon({ name: 'x', size: 32, class: 'custom' });
    expect(big.style.width).toBe('32px');
    expect(big.style.height).toBe('32px');
    expect(big.getAttribute('class')).toContain('custom');
  });

  it('returns a new node per call that shares structure', () => {
    const a = Icon({ name: 'layers', size: 16 });
    const b = Icon({ name: 'layers', size: 24 });
    expect(a).not.toBe(b);
    expect(a.firstElementChild).not.toBe(b.firstElementChild);
    expect(a.innerHTML).toBe(b.innerHTML);
    expect(a.style.width).toBe('16px');
    expect(b.style.width).toBe('24px');
  });

  it('does not leak per-instance attributes into the template', () => {
    Icon({ name: 'search', label: 'Find', class: 'one', size: 40 });
    const next = Icon({ name: 'search' });
    expect(next.getAttribute('aria-label')).toBeNull();
    expect(next.getAttribute('role')).toBeNull();
    expect(next.style.width).toBe('');
    expect(next.getAttribute('class')).not.toContain('one');
  });

  it('is decorative without a label', () => {
    const svg = Icon({ name: 'eye' });
    expect(svg.getAttribute('aria-hidden')).toBe('true');
    expect(svg.hasAttribute('role')).toBe(false);
    expect(svg.hasAttribute('aria-label')).toBe(false);
  });

  it('is an image with a label', () => {
    const svg = Icon({ name: 'eye', label: 'Visible' });
    expect(svg.getAttribute('role')).toBe('img');
    expect(svg.getAttribute('aria-label')).toBe('Visible');
    expect(svg.hasAttribute('aria-hidden')).toBe(false);
  });

  describe('a glyph', () => {
    const glyph = '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M12 3v18"/>' as const;

    it('renders its markup in the SVG namespace, with the same attributes as a name', () => {
      const svg = Icon({ name: glyph, size: 20, label: 'Matrix' });
      expect(svg.namespaceURI).toBe(SVG_NS);
      expect(svg.getAttribute('viewBox')).toBe('0 0 24 24');
      expect(svg.getAttribute('stroke')).toBe('currentColor');
      expect(svg.getAttribute('stroke-width')).toBe('2');
      expect(Array.from(svg.children).map((c) => c.localName)).toEqual(['rect', 'path']);
      for (const child of Array.from(svg.children)) expect(child.namespaceURI).toBe(SVG_NS);
      expect(svg.style.width).toBe('20px');
      expect(svg.getAttribute('aria-label')).toBe('Matrix');
    });

    it('is parsed once: a second icon of the same glyph clones the template', () => {
      const other = '<circle cx="12" cy="12" r="5"/>' as const;
      const make = vi.spyOn(document, 'createElementNS');
      const a = Icon({ name: other });
      const b = Icon({ name: other });
      expect(make).toHaveBeenCalledTimes(1);
      make.mockRestore();
      expect(a).not.toBe(b);
      expect(a.innerHTML).toBe(b.innerHTML);
      expect(a.firstElementChild).not.toBe(b.firstElementChild);
    });

    it('leaves the names working beside it', () => {
      Icon({ name: glyph });
      expect(Icon({ name: 'eye' }).children.length).toBeGreaterThan(0);
      expect(Icon({ name: 'cartoon' }).querySelector('path')).not.toBeNull();
    });
  });

  it('throws for unknown names', () => {
    expect(() => Icon({ name: 'nope' as IconName })).toThrow();
  });
});
