/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { checklistMatches, checklistSummary } from '../checklist.js';

describe('checklist (params §3)', () => {
  const words = { none: 'None', all: 'All drawings', some: (n: number, t: number) => `${n} of ${t}` };
  const others = (n: number) => `+ ${n} other`;
  it('the summary at none, one, two, many and all', () => {
    expect(checklistSummary([], 7, words, 0, others)).toBe('None');
    expect(checklistSummary(['Outline'], 7, words, 0, others)).toBe('Outline');
    expect(checklistSummary(['Outline', 'Dots & lines'], 7, words, 0, others)).toBe('Outline, Dots & lines');
    expect(checklistSummary(['a', 'b', 'c'], 7, words, 0, others)).toBe('3 of 7');
    expect(checklistSummary(['a', 'b'], 2, words, 0, others)).toBe('All drawings');
    // the one option of one is named
    expect(checklistSummary(['Outline'], 1, words, 0, others)).toBe('Outline');
    // values outside the options: counted after, and every option is then not all
    expect(checklistSummary(['Outline'], 7, words, 1, others)).toBe('Outline + 1 other');
    expect(checklistSummary(['a', 'b'], 2, words, 1, others)).toBe('a, b + 1 other');
    expect(checklistSummary([], 7, words, 2, others)).toBe('+ 2 other');
  });
  it('a search matches the label (never the id), case aside', () => {
    expect(checklistMatches('Dots & lines', ' dots ')).toBe(true);
    expect(checklistMatches('Dots & lines', 'and-st')).toBe(false);
    expect(checklistMatches('Outline', 'surf')).toBe(false);
    expect(checklistMatches('Outline', '')).toBe(true);
  });
});
