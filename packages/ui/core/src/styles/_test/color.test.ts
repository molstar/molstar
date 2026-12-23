/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { colorHex, parseCssColor, rgba32 } from '../color.js';

/** A color's `0xRRGGBB`, its alpha left out. */
const rgbOf = (text: string) => parseCssColor(text)?.[0];

describe('a CSS color as a number', () => {
  it('parses the colors an app sets', () => {
    expect(rgbOf('#abc')).toBe(0xaabbcc);
    expect(rgbOf('#A1B2C3')).toBe(0xa1b2c3);
    expect(rgbOf('#a1b2c3ff')).toBe(0xa1b2c3);
    expect(rgbOf('rgb(1, 2, 3)')).toBe(0x010203);
    expect(rgbOf('rgba(255 0 0 / 0.5)')).toBe(0xff0000);
    expect(rgbOf(' black ')).toBe(0);
    expect(rgbOf('linear-gradient(red, blue)')).toBeUndefined();
    expect(colorHex(0x0a0b0c)).toBe('#0a0b0c');
  });

  it('parses names, hsl(), percent channels, alphas and transparent', () => {
    expect(rgbOf('navy')).toBe(0x000080);
    expect(rgbOf('PapayaWhip')).toBe(0xffefd5);
    expect(rgbOf('rgb(50% 0% 0%)')).toBe(0x800000);
    expect(rgbOf('rgba(100%, 50%, 0%, 0.5)')).toBe(0xff8000);
    expect(rgbOf('hsl(0 0% 5%)')).toBe(0x0d0d0d);
    expect(rgbOf('hsla(120, 100%, 25%, 1)')).toBe(0x008000);
    expect(rgbOf('hsl(0.5turn 100% 50%)')).toBe(0x00ffff);
    expect(rgbOf('#0008')).toBe(0x000000);
    expect(parseCssColor('#00000080')?.[1]).toBeCloseTo(0.5, 2);
    expect(parseCssColor('rgb(0 0 0 / 0%)')).toEqual([0, 0]);
    expect(parseCssColor('transparent')).toEqual([0, 0]);
    expect(rgbOf('oklch(0.2 0 0)')).toBeUndefined();
    expect(rgbOf('var(--bg)')).toBeUndefined();
    expect(rgbOf('constructor')).toBeUndefined();
    expect(rgbOf('rgb(1, 2)')).toBeUndefined();
  });

  it('reads what a browser computes a mix to: `color(srgb …)`, clamped to sRGB', () => {
    expect(parseCssColor('color(srgb 0 1 0)')).toEqual([0x00ff00, 1]);
    expect(parseCssColor('color(srgb 0.5 none 100% / 0.25)')).toEqual([0x8000ff, 0.25]);
    expect(parseCssColor('color(srgb 1.2 -0.1 1e-7 / 50%)')).toEqual([0xff0000, 0.5]);
    expect(parseCssColor('color(srgb 1 1)')).toBeUndefined();
    expect(parseCssColor('color(display-p3 1 0 0)')).toBeUndefined();
    expect(parseCssColor('color-mix(in oklab, red, blue)')).toBeUndefined();
  });

  it('with its alpha as one number', () => {
    expect(rgba32([0xff8001, 0.5])).toBe(0xff800180);
    expect(rgba32([0, 1])).toBe(0x000000ff);
  });
});
