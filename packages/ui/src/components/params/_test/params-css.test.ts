/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The narrow form's thresholds (styles §5), measured in a browser on the Struct* patterns and the Settings mock at 280,
// 260, 250, 240, 200 and 180, held here as text: jsdom evaluates no container query.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/params-form.module.css.ts'), 'utf8');
/** The body of the `@container (<query>)` block. */
const container = (query: string) => {
  const at = css.indexOf(`@container ${query} {`);
  if (at < 0) return '';
  const end = css.indexOf('\n}', at);
  return css.slice(at, end);
};
const c = (name: string) => `\\.msui-params-params-form-${name}`;
const px = (query: string) => Number(/width < (\d+)px/.exec(query)?.[1]);

describe('params form CSS: the narrow form (styles §5)', () => {
  const queries = [...css.matchAll(/@container (\(width < \d+px\)) \{/g)].map((m) => m[1]);
  const stack = queries.find((q) =>
    new RegExp(`${c('row')} \\{\\s*grid-template-columns: minmax\\(0, 1fr\\)`).test(container(q)),
  )!;
  const cap = queries.find((q) => new RegExp(`${c('label')} \\{\\s*max-width: 40cqi`).test(container(q)))!;
  const drop = queries.find((q) =>
    new RegExp(`${c('slider')} > ${c('range')} \\{\\s*display: none`).test(container(q)),
  )!;

  it('the form stacks before the value column beside a capped label is under 120 px (a slider keeps its track)', () => {
    expect(stack && cap && drop).toBeTruthy();
    const gap = 12;
    // The narrowest side-by-side form is the stacking threshold; its value column beside a 40% label.
    expect(0.6 * px(stack) - gap).toBeGreaterThanOrEqual(120);
    // Above the cap's range a label takes at most half: its value column is still 120 or more.
    expect(0.5 * px(cap) - gap).toBeGreaterThanOrEqual(120);
    expect(px(cap)).toBeGreaterThan(px(stack));
  });

  it('the track drops only under 100 px, below any value column a form leaves side by side or stacked', () => {
    expect(px(drop)).toBeLessThanOrEqual(100);
    expect(px(drop)).toBeLessThan(0.6 * px(stack) - 12);
  });

  it('a stacked label is the whole row, not capped', () => {
    expect(container(stack)).toMatch(new RegExp(`& > ${c('label')} \\{\\s*min-width: 0;\\s*max-width: none;`));
  });
});

describe('params form CSS: a row that wraps (params §2)', () => {
  const at = css.indexOf('@container (width < 300px) {');
  const block = at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));

  it('a row holding a wide control stacks its label over it in a form under 300 px, the label whole', () => {
    expect(block).toMatch(/:has\(\s*> \.msui-params-params-form-control \[data-wide\]\)/);
    expect(block).toMatch(/grid-template-columns: minmax\(0, 1fr\)/);
    expect(block).toMatch(new RegExp(`& > ${c('label')} \\{\\s*min-width: 0;\\s*max-width: none;`));
  });

  it('the form is wide enough beside a half-width label column for the vector’s three fields, read from the rule', () => {
    const wide = px('(width < 300px)');
    const query = [...css.matchAll(/@container (\(width < \d+px\)) \{/g)]
      .map((m) => m[1])
      .find((q) => container(q).includes('[data-wide]'))!;
    expect(px(query)).toBe(wide);
    const gap = 12;
    const fieldGap = 4;
    const field = (0.5 * px(query) - gap - 2 * fieldGap) / 3;
    // side by side from the threshold: each field at least 40 px; stacked above the narrow form's own stack
    expect(field).toBeGreaterThanOrEqual(40);
    expect(px(query)).toBeGreaterThan(220);
  });
});
