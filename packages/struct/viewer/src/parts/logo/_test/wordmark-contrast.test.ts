/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The glass wordmark reads on its header in every theme (the logo's tokens, logo.css): each logo color against the
// dark themes' background and header surface, at least 3:1 (WCAG's for graphics); and the colors are read from probes
// that have a box, so `light-dark()` resolves by the theme's color scheme (a box-less probe read the light colors on a
// dark theme). jsdom resolves no color scheme: the tokens and the rule are read from the CSS's text.

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const read = (file: string) => readFileSync(file, 'utf8');
const foundations = read(createRequire(import.meta.url).resolve('@molstar/ui/styles/foundations.css'));
const own = (name: string) => read(path.resolve(import.meta.dirname, '..', name));
const tokens = own('logo.css');

const hex = (h: string) => [1, 3, 5].map((i) => Number.parseInt(h.slice(i, i + 2), 16) / 255);
const channel = (c: number) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
const luminance = (rgb: number[]) => {
  const [r, g, b] = rgb.map(channel);
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
};
const contrast = (a: number[], b: number[]) => {
  const [l1, l2] = [luminance(a), luminance(b)].sort((x, y) => y - x);
  return (l1 + 0.05) / (l2 + 0.05);
};
/** A rough surface: the background a tenth toward the shade (the header's surface is a step of it). */
const toward = (a: number[], b: number[], t: number) => a.map((x, i) => x + (b[i] - x) * t);

/** A theme's own base color (`--msui-bg`, `--msui-shade`) and its color scheme. */
function theme(name: string) {
  const at = foundations.indexOf(`[data-msui-theme="${name}"] {`);
  const block = foundations.slice(at, foundations.indexOf('}', at));
  const value = (token: string) => block.match(new RegExp(`${token}: (#[0-9a-f]{3,6})`))![1];
  const full = (h: string) => (h.length === 4 ? `#${h[1]}${h[1]}${h[2]}${h[2]}${h[3]}${h[3]}` : h);
  return {
    scheme: block.match(/color-scheme: (\w+)/)![1] as 'light' | 'dark',
    bg: hex(full(value('--msui-bg'))),
    shade: hex(full(value('--msui-shade'))),
  };
}

/** The logo's four colors, light and dark (`light-dark()`). */
const logo = [1, 2, 3, 4].map((n) => {
  const m = tokens.match(new RegExp(`--struct-logo-${n}: light-dark\\((#[0-9a-f]{6}), (#[0-9a-f]{6})\\)`))!;
  return { light: hex(m[1]), dark: hex(m[2]) };
});

describe('the glass wordmark reads in every theme', () => {
  // The dark themes (the author's look: nearly invisible on the dark header). The light theme's brand colors are the
  // brand's: its gold (1.8:1) and sage (2.8:1) are an open question for the author, not this test's to change.
  for (const name of ['dark', 'blue', 'contrast']) {
    it(`${name}: each logo color at least 3:1 on the background and the header's surface`, () => {
      const t = theme(name);
      expect(t.scheme).toBe('dark');
      for (const c of logo) {
        expect(contrast(c.dark, t.bg)).toBeGreaterThanOrEqual(3);
        expect(contrast(c.dark, toward(t.bg, t.shade, 0.1))).toBeGreaterThanOrEqual(3);
      }
    });
  }

  it('light: the word reads by its brown and its blue (at least 3:1), the gradient between them the brand’s', () => {
    const t = theme('light');
    expect(contrast(logo[0].light, t.bg)).toBeGreaterThanOrEqual(3);
    expect(contrast(logo[3].light, t.bg)).toBeGreaterThanOrEqual(3);
  });

  it('the colors are read from probes with a box (never `display: none`), hidden and taking no room', () => {
    const css = own('glass-mark.module.css');
    const probe = css.slice(css.indexOf('.probe {'), css.indexOf('&[data-n="1"]'));
    expect(probe).not.toContain('display: none');
    expect(probe).toContain('visibility: hidden');
    expect(probe).toContain('width: 0');
    expect(probe).toContain('position: absolute');
  });
});
