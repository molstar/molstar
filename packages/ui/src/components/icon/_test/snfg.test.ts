/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SnfgGlyph, type SnfgShape } from '../snfg.js';

const Shapes: SnfgShape[] = [
  'sphere',
  'cube',
  'crossed-cube',
  'divided-diamond',
  'cone',
  'divided-cone',
  'flat-box',
  'star',
  'diamond',
  'flat-diamond',
  'flat-hexagon',
  'pentagon',
];

describe('SnfgGlyph', () => {
  it('every SNFG shape: filled with its color, outlined in currentColor, sized as an icon', () => {
    for (const shape of Shapes) {
      const svg = SnfgGlyph({ shape, colors: ['#00a651'] });
      expect(svg.dataset.snfg).toBe(shape);
      expect(svg.getAttribute('viewBox')).toBe('0 0 24 24');
      const parts = [...svg.children];
      expect(parts.at(-1)!.getAttribute('stroke')).toBe('currentColor');
      expect(parts.at(-1)!.getAttribute('fill')).toBe('none');
      expect(parts[0].getAttribute('fill')).toBe(
        shape.startsWith('divided') || shape === 'crossed-cube' ? '#ffffff' : '#00a651',
      );
      expect(svg.getAttribute('aria-hidden')).toBe('true');
    }
  });

  it('a divided shape in two: its second color under, its first half over', () => {
    const svg = SnfgGlyph({ shape: 'divided-diamond', colors: ['#0090bc', '#f1ece1'] });
    const [under, half] = [...svg.querySelectorAll('polygon')];
    expect(under.getAttribute('fill')).toBe('#f1ece1');
    expect(half.getAttribute('fill')).toBe('#0090bc');
    expect(half.getAttribute('points')).toBe('12,3 21,12 3,12');
  });

  it('a label names it (role img); a size overrides the context', () => {
    const svg = SnfgGlyph({ shape: 'sphere', colors: ['#00a651'], label: 'β-D-mannopyranose (BMA)', size: 12 });
    expect(svg.getAttribute('role')).toBe('img');
    expect(svg.getAttribute('aria-label')).toBe('β-D-mannopyranose (BMA)');
    expect(svg.style.width).toBe('12px');
  });
});
