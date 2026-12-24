/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import * as Stories from '../_stories/table.stories.js';

// The stories are the contract (table §1): Bounded says it shows the first of more, sorts and selects; Empty its line.
// Both themes, axe clean.

afterEach(() => {
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

const draw = async (story: unknown) => {
  const el = (story as { render: () => HTMLElement }).render();
  document.body.append(el);
  await Promise.resolve();
  flush();
  return el;
};

describe('Table stories', () => {
  it('Bounded: the first 1,000 of 50,000, a window of them, a sort, a selection and a row menu; axe clean', async () => {
    const el = await draw(Stories.Bounded_);
    const grids = [...el.querySelectorAll<HTMLElement>('[role="grid"]')];
    expect(grids).toHaveLength(2);
    const grid = grids[0];
    expect(grid.getAttribute('aria-rowcount')).toBe('50001');
    expect(grid.querySelector('[role="row"]')!.lastElementChild!.textContent).toBe('First 1K of 50K');
    const rows = grid.querySelectorAll('[role="row"]:not([aria-rowindex="1"])');
    expect(rows.length).toBeLessThan(120);
    // sort by size, descending: the largest first
    const size = grid.querySelectorAll<HTMLElement>('[role="columnheader"]')[2];
    size.click();
    size.click();
    flush();
    expect(size.getAttribute('aria-sort')).toBe('descending');
    const first = grid.querySelector<HTMLElement>('[aria-rowindex="2"]')!;
    first.children[0].dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(first.getAttribute('aria-selected')).toBe('true');
    // its menu from the keyboard
    (document.activeElement as HTMLElement).dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ContextMenu', bubbles: true, cancelable: true }),
    );
    expect(document.querySelector('[role=menu]')?.textContent).toContain('Copy name');
    document
      .querySelector('[role=menu]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(await axeViolations(el)).toBe('');
  });

  it("Empty: the header and the caller's line; axe clean", async () => {
    const el = await draw(Stories.Empty);
    expect(el.querySelectorAll('[role="grid"]')).toHaveLength(2);
    expect(el.textContent).toContain('No files match');
    // each theme's grid one row: the caller's line in one cell across the columns
    expect(el.querySelectorAll('[role="gridcell"]')).toHaveLength(2);
    expect(await axeViolations(el)).toBe('');
  });
});
