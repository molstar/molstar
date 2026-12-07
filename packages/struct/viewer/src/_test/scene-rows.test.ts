// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { rowsUnder } from './scene-rows.js';

describe('rowsUnder', () => {
  const tree = document.createElement('div');
  tree.innerHTML = [1, 2, 2, 3, 1, 2]
    .map((level, i) => `<div role="treeitem" aria-level="${level}" id="r${i}"></div>`)
    .join('');
  const row = (i: number) => tree.querySelector<HTMLElement>(`#r${i}`)!;
  const ids = (rows: HTMLElement[]) => rows.map((r) => r.id);

  it('the deeper rows up to the next at its level or above', () => {
    expect(ids(rowsUnder(tree, row(0)))).toEqual(['r1', 'r2', 'r3']);
    expect(ids(rowsUnder(tree, row(2)))).toEqual(['r3']);
  });

  it('none for a data row, the rest of the tree for the last', () => {
    expect(rowsUnder(tree, row(1))).toEqual([]);
    expect(ids(rowsUnder(tree, row(4)))).toEqual(['r5']);
    expect(rowsUnder(tree, row(5))).toEqual([]);
  });
});
