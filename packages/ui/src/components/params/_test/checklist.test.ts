/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { checklistMatches, checklistSummary } from '../checklist.js';

describe('checklist (params §3)', () => {
  const words = { none: 'None', all: 'All representations', some: (n: number, t: number) => `${n} of ${t}` };
  const others = (n: number) => `+ ${n} other`;
  it('the summary at none, one, two, many and all', () => {
    expect(checklistSummary([], 7, words, 0, others)).toBe('None');
    expect(checklistSummary(['Cartoon'], 7, words, 0, others)).toBe('Cartoon');
    expect(checklistSummary(['Cartoon', 'Ball & Stick'], 7, words, 0, others)).toBe('Cartoon, Ball & Stick');
    expect(checklistSummary(['a', 'b', 'c'], 7, words, 0, others)).toBe('3 of 7');
    expect(checklistSummary(['a', 'b'], 2, words, 0, others)).toBe('All representations');
    // the one option of one is named
    expect(checklistSummary(['Cartoon'], 1, words, 0, others)).toBe('Cartoon');
    // values outside the options: counted after, and every option is then not all
    expect(checklistSummary(['Cartoon'], 7, words, 1, others)).toBe('Cartoon + 1 other');
    expect(checklistSummary(['a', 'b'], 2, words, 1, others)).toBe('a, b + 1 other');
    expect(checklistSummary([], 7, words, 2, others)).toBe('+ 2 other');
  });
  it('a search matches the label (never the id), case aside', () => {
    expect(checklistMatches('Ball & Stick', ' ball ')).toBe(true);
    expect(checklistMatches('Ball & Stick', 'and-st')).toBe(false);
    expect(checklistMatches('Cartoon', 'surf')).toBe(false);
    expect(checklistMatches('Cartoon', '')).toBe(true);
  });
});
