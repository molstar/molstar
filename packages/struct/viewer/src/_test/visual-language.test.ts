/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
// @ts-expect-error: a plain script beside the package (its own CLI), no types
import { lintFiles, lintSource } from '../../_lint/visual-language.mjs';

// The visual language's lint-able subset (viewer › Visual language › Lint): the viewer's sources pass it, and each rule
// catches what it names.

type Problem = { rule: string; line: number };
const rules = (src: string, file = 'x.tsx') => (lintSource(src, file) as Problem[]).map((p) => p.rule);

describe('the visual-language lint', () => {
  it("the viewer's sources pass", () => {
    expect(lintFiles()).toEqual([]);
  });

  it('catches a raw control, a look set inline, the accent and a hard-coded color', () => {
    expect(rules('const b = <button type="button">Go</button>;')).toEqual(['raw-control']);
    expect(rules('<input value="x" />')).toEqual(['raw-control']);
    expect(rules('<div style="padding: 4px; display: flex">')).toEqual(['inline-look']);
    expect(rules("<div style={'border-radius: 6px'}>")).toEqual(['inline-look']);
    expect(rules('<span style="width: 12rem; color: #ff0000">')).toEqual(['inline-look', 'hard-color']);
    expect(rules('const css = "--msui-accent";', 'x.ts')).toEqual(['accent']);
  });

  it('allows layout, comments, and a line opted out with its reason', () => {
    expect(rules('<div style="display: grid; gap: var(--msui-space-2); width: 340px">')).toEqual([]);
    expect(rules('// a <button> in a comment, --msui-accent too')).toEqual([]);
    expect(rules('// visual-language-ignore: a data color\n<span style="background: #5fae8b">')).toEqual([]);
    // a .ts file's angle brackets are generics, not JSX
    expect(rules('const m = new Map<button, x>();', 'x.ts')).toEqual([]);
  });
});
