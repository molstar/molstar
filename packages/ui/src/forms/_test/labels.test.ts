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

  it('a word in capitals kept; case and digit boundaries split; names spelled per word or pair', () => {
    expect(nameToLabel('rmsd')).toBe('RMSD');
    expect(nameToLabel('RMSD')).toBe('RMSD');
    expect(nameToLabel('SASA')).toBe('SASA');
    expect(nameToLabel('sasaRadius')).toBe('SASA radius');
    expect(nameToLabel('RMSDValue')).toBe('RMSD value');
    expect(nameToLabel('pdbeUrl')).toBe('PDBe URL');
    expect(nameToLabel('useHiZ')).toBe('Use Hi-Z');
    expect(nameToLabel('blur2D')).toBe('Blur 2D');
    expect(nameToLabel('ssao')).toBe('SSAO');
    // a color map's keys (secondary structure's): molecule types in capitals
    expect(nameToLabel('dna')).toBe('DNA');
    expect(nameToLabel('threeTenHelix')).toBe('3-10 helix');
    expect(nameToLabel('piHelix')).toBe('Pi helix');
    expect(nameToLabel('probeRadiusÅ')).toBe('Probe radius Å');
    expect(nameToLabel('offsetZ')).toBe('Offset Z');
    // element symbols as names
    expect(nameToLabel('Fe')).toBe('Fe');
    expect(nameToLabel('FE')).toBe('FE');
    expect(nameToLabel('carbonC')).toBe('Carbon C');
  });
});
