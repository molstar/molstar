/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lit step (styles §8.5, `--msui-step-lit`): a row lit from elsewhere reads apart from a member's selected fill
// (the selected step) and from the surface it sits on, in every theme, read from the foundations' own steps.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';

const css = readFileSync(new URL('../foundations.css', import.meta.url), 'utf8');

/** A theme's steps (its first block: `[data-msui-theme="<name>"]`; light's is shared with `:root`). */
function steps(name: string): Record<string, number> {
  const start = css.indexOf(`[data-msui-theme="${name}"] {`);
  const block = css.slice(start, css.indexOf('}', start));
  const out: Record<string, number> = {};
  for (const m of block.matchAll(/--msui-step-([\w-]+):\s*([\d.]+)%;/g)) out[m[1]] = Number(m[2]);
  return out;
}

describe('the lit step', () => {
  it.each(['light', 'dark', 'blue', 'contrast', 'auto'])('%s: nearer the surface than the selected fill', (name) => {
    const s = steps(name);
    expect(s.lit, name).toBeDefined();
    // the surface (step 1) to the selected fill (step 4): lit is farther from the fill than from the surface
    expect(s['4'] - s.lit).toBeGreaterThan(s.lit - s['1']);
    // and still a step above the surface, short of the pointer's hover
    expect(s.lit - s['1']).toBeGreaterThanOrEqual(s['2'] - s['1']);
    expect(s.lit).toBeLessThan(s['3']);
  });

  it('a lit row takes it, the pointer’s hover keeps the hover step, in the tree and the lists', () => {
    expect(css).toMatch(
      /--msui-control-lit: color-mix\(in oklab, var\(--msui-bg\), var\(--msui-shade\) var\(--msui-step-lit\)\);/,
    );
    const tree = readFileSync(new URL('../../components/tree/tree.module.css', import.meta.url), 'utf8');
    expect(tree).toMatch(/&\[data-lit\],\s*&\[data-hover\] \{\s*background: var\(--msui-control-lit\);/);
    expect(tree).toMatch(/&:hover \{\s*background: var\(--msui-control-hover\);/);
    const list = readFileSync(
      new URL('../../components/virtual-list/virtual-list.module.css', import.meta.url),
      'utf8',
    );
    // as light as one class: a row's own hover (`.row:hover`, two or more) wins over it, as in the tree
    const rule = list.match(/\n([^\n{]*\[data-lit\][^\n{]*) \{\s*background: var\(--msui-control-lit\);/)?.[1];
    expect(rule).toBe('.window > :where([data-lit]:not([aria-selected="true"]))');
  });
});
