/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The well on content's own color (styles §1, `--msui-surface-well`): every theme's well stands apart from its base at
// least as light's does, a dark base by more (its mix larger, as its steps are), read from the foundations' own text.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';

const css = readFileSync(new URL('../foundations.css', import.meta.url), 'utf8');

/** A theme's base declarations (its first block: `[data-msui-theme="<name>"]`, light's `:root`). */
function theme(name: string): Record<string, string> {
  const start = css.indexOf(`[data-msui-theme="${name}"] {`);
  const block = css.slice(start, css.indexOf('}', start));
  const out: Record<string, string> = {};
  for (const m of block.matchAll(/(--msui-[\w-]+):\s*([^;]+);/g)) out[m[1]] = m[2].trim();
  return out;
}

const rgb = (hex: string) => {
  const h = hex.length === 4 ? `#${[...hex.slice(1)].map((c) => c + c).join('')}` : hex;
  return [1, 3, 5].map((i) => Number.parseInt(h.slice(i, i + 2), 16));
};
const luminance = (c: number[]) => {
  const [r, g, b] = c.map((v) => {
    const x = v / 255;
    return x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4;
  });
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
};
const ratio = (a: number[], b: number[]) => {
  const [x, y] = [luminance(a), luminance(b)].sort((p, q) => q - p);
  return (x + 0.05) / (y + 0.05);
};

/** The well over a base (`color-mix(in srgb, text p%, base)`) and its contrast to that base. */
function wellContrast(name: string, base?: string): number {
  const t = theme(name);
  const p = Number.parseFloat(t['--msui-well-mix']) / 100;
  const bg = rgb(base ?? t['--msui-bg']);
  const fg = rgb(t['--msui-fg']);
  return ratio(
    fg.map((v, i) => v * p + bg[i] * (1 - p)),
    bg,
  );
}

describe('the well on content’s own color', () => {
  it('every theme sets its mix; the derived well reads it over the base', () => {
    for (const name of ['light', 'dark', 'blue', 'contrast']) expect(theme(name)['--msui-well-mix']).toMatch(/%$/);
    expect(css).toContain(
      '--msui-surface-well: color-mix(in srgb, var(--msui-text) var(--msui-well-mix), var(--msui-bg));',
    );
  });

  it('a dark theme’s well stands apart at least as light’s does, on its base and on a black canvas', () => {
    const light = wellContrast('light');
    expect(light).toBeGreaterThan(1.15);
    for (const name of ['dark', 'blue', 'contrast']) {
      expect(wellContrast(name)).toBeGreaterThanOrEqual(light);
      expect(Number.parseFloat(theme(name)['--msui-well-mix'])).toBeGreaterThan(
        Number.parseFloat(theme('light')['--msui-well-mix']),
      );
    }
    // the canvas a dark band sits on is often black: still apart as light's on white
    expect(wellContrast('dark', '#000000')).toBeGreaterThanOrEqual(wellContrast('light', '#ffffff'));
  });
});
