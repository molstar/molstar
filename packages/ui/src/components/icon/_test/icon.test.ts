/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { LucideIcons } from '../_generated/lucide.js';
import { Icon, type IconGlyph, type IconName, registerIcons } from '../icon.js';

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

  it("renders every icon of the set and the library's mark", () => {
    for (const name of [...Object.keys(LucideIcons), 'molstar'] as IconName[]) {
      expect(Icon({ name }).children.length).toBeGreaterThan(0);
    }
  });

  it('has a clock glyph (a time, a duration)', () => {
    expect(Object.keys(LucideIcons)).toContain('clock');
    expect(Icon({ name: 'clock' }).children.length).toBeGreaterThan(0);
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
      const first = make.mock.calls.length;
      expect(first).toBeGreaterThan(0);
      const b = Icon({ name: other });
      expect(make).toHaveBeenCalledTimes(first);
      make.mockRestore();
      expect(a).not.toBe(b);
      expect(a.innerHTML).toBe(b.innerHTML);
      expect(a.firstElementChild).not.toBe(b.firstElementChild);
    });

    it('keeps shapes and drops nothing it allows: nested groups, geometry, stroke', () => {
      const svg = Icon({
        name: '<g stroke-width="1.5"><path d="M1 1h4" stroke-linecap="butt"/><circle cx="5" cy="5" r="2"/></g>',
      });
      expect(svg.querySelector('g > path')?.getAttribute('d')).toBe('M1 1h4');
      expect(svg.querySelector('g > circle')?.getAttribute('r')).toBe('2');
    });

    it('never injects script, images, handlers or links: it throws and renders nothing', () => {
      const bad = [
        '<image href="x" onerror="alert(1)"/>',
        '<path d="M0 0" onload="alert(1)"/>',
        '<path d="M0 0" onclick="alert(1)"/>',
        '<script>alert(1)</script>',
        '<foreignObject><div>x</div></foreignObject>',
        '<use href="https://evil.test/x.svg#a"/>',
        '<path d="M0 0" href="javascript:alert(1)"/>',
        '<path d="M0 0" style="fill:red"/>',
        '<g><path d="M0 0"/><text>x</text></g>',
        '<path d="M0 0">',
      ] as const;
      for (const name of bad) expect(() => Icon({ name }), name).toThrow(/icon glyph/);
      expect(document.querySelector('image, script, foreignObject')).toBeNull();
    });

    it('is cached after it passes, never after it fails', () => {
      const name = '<path d="M0 0" onload="x"/>' as const;
      expect(() => Icon({ name })).toThrow();
      expect(() => Icon({ name })).toThrow();
    });

    it('leaves the names working beside it', () => {
      Icon({ name: glyph });
      expect(Icon({ name: 'eye' }).children.length).toBeGreaterThan(0);
      expect(Icon({ name: 'molstar' }).querySelector('path')).not.toBeNull();
    });
  });

  it('draws circle-help for unknown names, inherited keys and non-strings, warned once a name', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const help = Icon({ name: 'circle-help' }).innerHTML;
    // a name only this test draws is warned exactly once; the others at most once (another file may have drawn them:
    // the warned names are module state the worker's files share)
    const names = ['icon-test-unknown', 'constructor', '__proto__', undefined, 3, null];
    for (const name of names) expect(Icon({ name: name as unknown as IconName }).innerHTML).toBe(help);
    for (const name of names) Icon({ name: name as unknown as IconName });
    const warned = (name: unknown) =>
      warn.mock.calls.filter((c) => String(c[0]).startsWith(`Unknown icon "${String(name)}"`)).length;
    expect(warned('icon-test-unknown')).toBe(1);
    for (const name of names) expect(warned(name), String(name)).toBeLessThanOrEqual(1);
  });
});

describe('registerIcons', () => {
  // A third app's glyphs: a lens and a slide (names no other app or the set has).
  const Lens: IconGlyph = '<circle cx="12" cy="12" r="7"/><path d="M12 5v14"/>';
  const Slide: IconGlyph = '<rect x="4" y="7" width="16" height="10" rx="2"/>';

  it("draws an app's glyph by name, parsed to the allowlist; removing it restores the unknown", () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const remove = registerIcons({ 'test-lens': Lens, 'test-slide': Slide });
    try {
      const svg = Icon({ name: 'test-lens' as IconName, size: 20 });
      expect(Array.from(svg.children).map((c) => c.localName)).toEqual(['circle', 'path']);
      expect(svg.getAttribute('stroke')).toBe('currentColor');
      expect(svg.style.width).toBe('20px');
      expect(Icon({ name: 'test-slide' as IconName }).querySelector('rect')).not.toBeNull();
      expect(warn).not.toHaveBeenCalled();
    } finally {
      remove();
    }
    expect(Icon({ name: 'test-lens' as IconName }).innerHTML).toBe(Icon({ name: 'circle-help' }).innerHTML);
  });

  it('keeps the first of a name taken twice, warned; the same glyph again is a no-op', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const first = registerIcons({ 'test-lens': Lens });
    const again = registerIcons({ 'test-lens': Lens });
    const other = registerIcons({ 'test-lens': Slide, eye: Slide, molstar: Slide });
    try {
      expect(warn).toHaveBeenCalledTimes(3);
      expect(String(warn.mock.calls[0]?.[0])).toMatch(/"test-lens" is taken/);
      expect(Icon({ name: 'test-lens' as IconName }).querySelector('circle')).not.toBeNull();
      expect(Icon({ name: 'eye' }).querySelector('rect')).toBeNull();
      again();
      other();
      expect(Icon({ name: 'test-lens' as IconName }).querySelector('circle')).not.toBeNull();
    } finally {
      first();
    }
  });

  it('refuses a registered glyph outside the allowlist when it draws', () => {
    const remove = registerIcons({ 'test-bad': '<image href="x"/>' });
    try {
      expect(() => Icon({ name: 'test-bad' as IconName })).toThrow(/icon glyph/);
    } finally {
      remove();
    }
  });
});
