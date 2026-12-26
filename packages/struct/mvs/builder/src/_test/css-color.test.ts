/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { hexOfCssColor } from '../css-color.js';
import { createMVSBuilder } from '../tree/mvs/mvs-builder.js';
import { ColorT } from '../tree/mvs/param-types.js';

describe('a color as a page has it', () => {
  it.each([
    ['rgb(128, 80, 128)', '#805080'],
    ['rgb(128 80 128 / 100%)', '#805080'],
    ['rgba(128,80,128,1)', '#805080'],
    ['rgb(100% 0% 100%)', '#ff00ff'],
    ['RGB(300, -5, 0)', '#ff0000'],
    ['hsl(120, 100%, 25%)', '#008000'],
    ['hsl(-240deg 100% 25%)', '#008000'],
    ['rgba(1, 2, 3, 0.5)', undefined],
    ['rgb(1, 2)', undefined],
    ['rgb(var(--x))', undefined],
    ['red', undefined],
  ])('%s: %s', (css, hex) => {
    expect(hexOfCssColor(css)).toBe(hex);
  });

  it('the builder writes hex, in lists and maps too, and touches no text', () => {
    const b = createMVSBuilder();
    b.canvas({ background_color: 'rgb(250, 248, 244)' });
    const s = b.download({ url: 'x' }).parse({ format: 'mmcif' }).modelStructure();
    s.component().representation().color({ color: 'hsl(0, 100%, 50%)' });
    s.component()
      .representation()
      .colorFromUri({
        uri: 'y',
        format: 'json',
        schema: 'all_atomic',
        palette: { kind: 'categorical', colors: { A: 'rgb(1, 2, 3)' } },
      });
    b.primitives({ label_color: 'rgb(0,0,255)' }).label({ position: [0, 0, 0], text: 'rgb(1, 2, 3)', label_size: 1 });
    const text = JSON.stringify(b.getState().root);
    for (const hex of ['#faf8f4', '#ff0000', '#010203', '#0000ff']) expect(text).toContain(hex);
    expect(text.match(/rgb/g)).toHaveLength(1);
  });

  it('a document with one is refused with the hex to write; a name of the language is no color', () => {
    const problem = (v: string) => {
      const r = ColorT.decode(v);
      return r._tag === 'Left' ? r.left[0].message : undefined;
    };
    expect(problem('rgb(128, 80, 128)')).toContain('write "#805080"');
    expect(problem('constructor')).toContain('not a valid color name');
    expect(problem('red')).toBeUndefined();
  });
});
