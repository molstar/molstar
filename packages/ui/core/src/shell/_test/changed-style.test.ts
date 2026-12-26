/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A changed view's mark as the style draws it (shell §3.2): the shell's own (a page's `data-changed` elsewhere is not
// marked), and seen in forced colors (a system color, not the accent's background the mode drops).

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated/shell.module.css.ts'), 'utf8');

describe('the changed mark’s style (shell §3.2)', () => {
  it('is scoped to the shell', () => {
    const selectors = [...css.matchAll(/^([^\n{}]*\[data-changed\][^\n{}]*)\{/gm)].map((m) => m[1].trim());
    expect(selectors.length).toBeGreaterThan(0);
    for (const s of selectors) expect(s.startsWith('.msui-shell-shell ')).toBe(true);
  });

  it('a small icon button’s dot is outside its glyph', () => {
    const at = css.indexOf('button[data-changed][data-icon-only]:before');
    expect(at).toBeGreaterThan(-1);
    expect(css.slice(at, css.indexOf('}', at))).toMatch(/top: calc\(-0?\.25 \* var\(--msui-unit\)\)/);
  });

  it('draws in forced colors with a system color', () => {
    const at = css.indexOf('@media (forced-colors: active)');
    expect(at).toBeGreaterThan(-1);
    const block = css.slice(at, css.indexOf('\n}', at));
    expect(block).toContain('[data-changed]');
    expect(block).toMatch(/canvastext|highlight/i);
  });
});
