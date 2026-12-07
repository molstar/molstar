/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { addLabelWords, nameToLabel } from '../labels.js';

describe('nameToLabel (sentence case, styles §2)', () => {
  it('the first word capitalized, the rest lower; initialisms in capitals; names spelled their own way', () => {
    expect(nameToLabel('pixelScale')).toBe('Pixel scale');
    expect(nameToLabel('rendersPerFrame')).toBe('Renders per frame');
    expect(nameToLabel('powerPreference')).toBe('Power preference');
    expect(nameToLabel('xr')).toBe('XR');
    expect(nameToLabel('targetFps')).toBe('Target FPS');
    expect(nameToLabel('hiZ')).toBe('Hi-Z');
    expect(nameToLabel('webgl2')).toBe('WebGL 2');
    expect(nameToLabel('whole_items')).toBe('Whole items');
    expect(nameToLabel('color-theme')).toBe('Color theme');
  });

  it('a word in capitals kept; case and digit boundaries split; names spelled per word or pair', () => {
    expect(nameToLabel('LOD')).toBe('LOD');
    expect(nameToLabel('SSAO')).toBe('SSAO');
    expect(nameToLabel('lodLevel')).toBe('LOD level');
    expect(nameToLabel('SSAOValue')).toBe('SSAO value');
    expect(nameToLabel('assetUrl')).toBe('Asset URL');
    expect(nameToLabel('useHiZ')).toBe('Use Hi-Z');
    expect(nameToLabel('blur2D')).toBe('Blur 2D');
    expect(nameToLabel('ssao')).toBe('SSAO');
    expect(nameToLabel('wboit')).toBe('WBOIT');
    expect(nameToLabel('useWebgpu')).toBe('Use WebGPU');
    expect(nameToLabel('piRadius')).toBe('Pi radius');
    expect(nameToLabel('resistanceΩ')).toBe('Resistance Ω');
    expect(nameToLabel('offsetZ')).toBe('Offset Z');
    // short names in capitals as given
    expect(nameToLabel('Fe')).toBe('Fe');
    expect(nameToLabel('FE')).toBe('FE');
    expect(nameToLabel('carbonC')).toBe('Carbon C');
  });

  it("carries no domain's words: a word an app has not added reads as any word", () => {
    expect(nameToLabel('psfWidth')).toBe('Psf width');
    expect(nameToLabel('fovDepth')).toBe('Fov depth');
    expect(nameToLabel('twoPhoton')).toBe('Two photon');
  });
});

describe('addLabelWords (styles §2)', () => {
  // A third app's words (a microscope's): names no other app adds.
  const Microscope = { initialisms: ['psf', 'FOV'], spelled: { twoPhoton: '2-photon', zstack: 'Z-stack' } };

  it("adds a domain's initialisms and spellings to every label; removing them restores the rule", () => {
    const remove = addLabelWords(Microscope);
    try {
      expect(nameToLabel('psfWidth')).toBe('PSF width');
      expect(nameToLabel('fovDepth')).toBe('FOV depth');
      expect(nameToLabel('twoPhoton')).toBe('2-photon');
      expect(nameToLabel('zstackCount')).toBe('Z-stack count');
    } finally {
      remove();
    }
    expect(nameToLabel('psfWidth')).toBe('Psf width');
    expect(nameToLabel('twoPhoton')).toBe('Two photon');
  });

  it("a word added twice is kept once: the first spelling stays, and the second call's removal leaves it", () => {
    const first = addLabelWords(Microscope);
    const again = addLabelWords({ initialisms: ['psf', 'url'], spelled: { twophoton: 'Two-Photon', webgl: 'webgl' } });
    try {
      again();
      expect(nameToLabel('psfWidth')).toBe('PSF width');
      expect(nameToLabel('twoPhoton')).toBe('2-photon');
      expect(nameToLabel('assetUrl')).toBe('Asset URL');
      expect(nameToLabel('webgl')).toBe('WebGL');
    } finally {
      first();
    }
  });
});
