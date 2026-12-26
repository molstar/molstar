/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color/color';
import { ThemeNames } from '../theme.js';
import { themeTokens, tokenColor } from './theme-css.js';

// Secondary text on every fill it lies on (styles §1): 4.5:1 (WCAG AA) in every theme, computed from the tokens.

const Fills = [
  '--msui-surface-sunken',
  '--msui-surface',
  '--msui-surface-raised',
  '--msui-surface-well',
  '--msui-control',
  '--msui-control-lit',
  '--msui-control-hover',
  '--msui-accent-muted',
];
const text = (path: string) => readFileSync(new URL(path, import.meta.url), 'utf8');
const Themes = ThemeNames.filter((t) => t !== 'auto');

const under = (ink: string, fills: readonly string[], tokens: Record<string, string>) =>
  fills
    .map((f) => [f, Color.contrast(tokenColor(ink, tokens), tokenColor(f, tokens))] as const)
    .filter(([, ratio]) => ratio < 4.5)
    .map(([f, ratio]) => `${ink} on ${f}: ${ratio.toFixed(2)}`);

describe.each([false, true])('secondary text, more contrast asked: %s', (more) => {
  it.each(Themes)('%s: muted at 4.5:1 on every fill, subtle on every one but the active', (theme) => {
    const t = themeTokens(theme, more);
    expect(under('--msui-text-muted', [...Fills, '--msui-control-active'], t)).toEqual([]);
    expect(under('--msui-text-subtle', Fills, t)).toEqual([]);
  });

  it.each(Themes)("%s: a menu's danger row at 4.5:1, at rest and marked (context-menu §1)", (theme) => {
    const ink = /&\[data-danger\] \{\s*color: ([^;]+);/.exec(
      text('../../components/context-menu/context-menu.module.css'),
    );
    const t = { ...themeTokens(theme, more), '--ink': ink![1] };
    expect(under('--ink', ['--msui-surface-raised', '--msui-control-hover'], t)).toEqual([]);
  });

  it.each(Themes)('%s: text, muted, subtle: each a step fainter', (theme) => {
    const t = themeTokens(theme, more);
    const [text, muted, subtle] = ['--msui-text', '--msui-text-muted', '--msui-text-subtle'].map((n) =>
      Color.contrast(tokenColor(n, t), tokenColor('--msui-surface', t)),
    );
    expect(text).toBeGreaterThan(muted);
    expect(muted).toBeGreaterThan(subtle);
  });
});

it('more contrast asked gives more in every theme, high contrast too', () => {
  for (const theme of Themes)
    for (const ink of ['--msui-text-muted', '--msui-text-subtle']) {
      const [plain, more] = [false, true].map((m) => {
        const t = themeTokens(theme, m);
        return Color.contrast(tokenColor(ink, t), tokenColor('--msui-surface', t));
      });
      expect(more, `${theme} ${ink}`).toBeGreaterThan(plain);
    }
});

it('auto in the dark is dark: the same tokens written twice', () => {
  const css = text('../foundations.css');
  const block = (head: string) => {
    const at = css.indexOf(head);
    return [...css.slice(at, css.indexOf('}', at)).matchAll(/--msui-[\w-]+: [^;]+;/g)].map((m) => m[0]);
  };
  expect(block('[data-msui-theme="auto"] {')).toEqual(block('[data-msui-theme="dark"] {'));
});

it('auto is light until the system is dark, inside a dark theme too', () => {
  expect(themeTokens('auto')).toEqual(themeTokens('light'));
  const css = text('../foundations.css');
  expect(css.indexOf('[data-msui-theme="auto"],')).toBeLessThan(css.indexOf('[data-msui-theme="auto"] {'));
});

it("the README's palette reads in the theme it is given with", () => {
  const readme = text('../../../README.md');
  const theme = /mountUi\(app, content, \{ theme: '(\w+)' \}\)/.exec(readme)![1];
  const t = themeTokens(theme);
  for (const [, name, value] of readme.matchAll(/^ {2}(--msui-[\w-]+): (.+);$/gm)) t[name] = value;
  for (const ink of ['--msui-text', '--msui-text-muted', '--msui-accent', '--msui-danger', '--msui-warning'])
    expect(under(ink, ['--msui-bg', '--msui-surface'], t)).toEqual([]);
});

it('the color scheme is a themed element’s, never the page’s that holds it (styles §1)', () => {
  const rules = [...text('../foundations.css').matchAll(/([^{};]+)\{([^{}]*)\}/g)];
  const schemes = rules.filter(([, , body]) => /^\s*color-scheme:/m.test(body)).map(([, selector]) => selector.trim());
  expect(schemes.length).toBeGreaterThan(4);
  for (const s of schemes.flatMap((x) => x.split(',')))
    expect(s.replace(/\/\*[\s\S]*?\*\//g, '').trim()).toMatch(/^\[data-msui-theme="\w+"\]$/);
});
