/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { nameToLabel } from '../labels.js';

describe('nameToLabel (sentence case, styles §2)', () => {
  it('the first word capitalized, the rest lower; initialisms in capitals; names spelled their own way', () => {
    expect(nameToLabel('pixelScale')).toBe('Pixel scale');
    expect(nameToLabel('rendersPerFrame')).toBe('Renders per frame');
    expect(nameToLabel('powerPreference')).toBe('Power preference');
    expect(nameToLabel('xr')).toBe('XR');
    expect(nameToLabel('targetFps')).toBe('Target FPS');
    expect(nameToLabel('hiZ')).toBe('Hi-Z');
    expect(nameToLabel('webgl2')).toBe('WebGL 2');
    expect(nameToLabel('whole_residues')).toBe('Whole residues');
    expect(nameToLabel('color-theme')).toBe('Color theme');
  });
});
