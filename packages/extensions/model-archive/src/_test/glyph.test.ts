/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Icon } from '@molstar/ui/components/icon/icon';
import { describe, expect, it } from 'vitest';
import { PaeGlyph } from '../struct/glyph.js';

describe('the PAE glyph', () => {
  it('passes the icon allowlist: the square, its cross, the two diagonal blocks', () => {
    const svg = Icon({ name: PaeGlyph, size: 16 });
    expect(Array.from(svg.children).map((c) => c.localName)).toEqual(['rect', 'path', 'rect', 'rect']);
    expect(svg.querySelector('script, image, foreignObject')).toBeNull();
  });
});
