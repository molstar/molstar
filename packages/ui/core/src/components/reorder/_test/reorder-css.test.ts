/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A reorderable list's grip shows as a row's action (styles §8.5): the foundations' rules, held as text (jsdom lays
// nothing out and has no hover), and their selectors matched against a list marked as `reorderRows` marks it.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

const css = readFileSync(path.resolve(import.meta.dirname, '../../../styles/_generated/foundations.css.ts'), 'utf8');
const block = (selector: string, from = 0) => {
  const at = css.indexOf(`${selector} {`, from);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

describe('reorder CSS: a grip on hover', () => {
  const idle = '.msui-reorder > * [data-grip]';
  const shown = '.msui-reorder > :is(:hover, :focus-within, [data-dragging]) [data-grip]';

  it('idle, a grip is transparent in its slot (opacity only, nothing moves); its row’s hover, focus or drag shows it', () => {
    const rule = block(idle);
    expect(rule).toContain('opacity: 0');
    expect(rule).not.toMatch(/display|visibility|width/);
    expect(css).toMatch(
      /\.msui-reorder > :is\(:hover, :focus-within, \[data-dragging\]\) \[data-grip\][^{]*\{\s*opacity: 1;/,
    );
  });

  it('without hover (touch) a grip always shows', () => {
    const media = css.indexOf('@media (hover: none)', css.indexOf(idle));
    expect(media).toBeGreaterThan(0);
    expect(block(idle, media)).toContain('opacity: 1');
  });

  it('the selectors match a grip in a marked list, and a dragged row’s grip', () => {
    const list = document.createElement('div');
    const row = document.createElement('div');
    row.dataset.id = 'a';
    const grip = document.createElement('span');
    grip.setAttribute('data-grip', '');
    row.append(grip);
    list.append(row);
    document.body.append(list);
    // The mark `reorderRows` sets (its own test renders it in a scope).
    list.classList.add('msui-reorder');
    expect(grip.matches(idle)).toBe(true);
    expect(grip.matches('.msui-reorder > [data-dragging] [data-grip]')).toBe(false);
    row.setAttribute('data-dragging', '');
    expect(grip.matches(shown.replace(':hover, :focus-within, ', ''))).toBe(true);
    list.remove();
  });
});
