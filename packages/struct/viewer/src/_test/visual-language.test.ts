/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import { fileURLToPath } from 'node:url';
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

  it('catches every form of an inline style and a control made by createElement', () => {
    expect(rules('<div style={{ display: "flex", borderRadius: 4 }}>')).toEqual(['inline-look']);
    expect(rules('<div\n  style={{\n    gap: 4,\n    backgroundColor: "#fff",\n  }}\n>')).toEqual([
      'inline-look',
      'hard-color',
    ]);
    expect(rules('<div style={`display: grid;\n  padding: 4px;`}>')).toEqual(['inline-look']);
    expect(rules("el.style.cssText = 'position: absolute; color: red';", 'x.ts')).toEqual(['inline-look']);
    expect(rules("el.style.background = 'rgb(0, 0, 0)';", 'x.ts')).toEqual(['inline-look', 'hard-color']);
    expect(rules("el.style.setProperty('margin-top', '4px');", 'x.ts')).toEqual(['inline-look']);
    expect(rules("const b = document.createElement('button');", 'x.ts')).toEqual(['raw-control']);
    // layout written by script stays allowed
    expect(rules("el.style.cssText = 'position: absolute; inset: 0; width: 100%';", 'x.ts')).toEqual([]);
    expect(rules("el.style.width = '12px';", 'x.ts')).toEqual([]);
    // the line a multi-line style starts on is the one named
    expect((lintSource('const a = 1;\n<div style={{\n  padding: 2,\n}}>', 'x.tsx') as Problem[])[0].line).toBe(2);
  });

  it('allows layout, comments, and a line opted out with its reason', () => {
    expect(rules('<div style="display: grid; gap: var(--msui-space-2); width: 340px">')).toEqual([]);
    expect(rules('// a <button> in a comment, --msui-accent too')).toEqual([]);
    expect(rules('// visual-language-ignore: a data color\n<span style="background: #5fae8b">')).toEqual([]);
    // a .ts file's angle brackets are generics, not JSX
    expect(rules('const m = new Map<button, x>();', 'x.ts')).toEqual([]);
  });
});

describe('the layout rules agree between the specs', () => {
  const read = (rel: string) =>
    fs.readFileSync(fileURLToPath(new URL(rel, import.meta.url)), 'utf8').replace(/\s+/g, ' ');
  const viewer = read('../../_spec/panels.md');
  const styles = read('../../../../ui/core/src/styles/_spec/README.md');

  it('one switch to a Select, in the same words (viewer › Layout L3, styles §5)', () => {
    const rule = 'A strip of names fits one line or is a `Select`';
    expect(viewer).toContain(rule);
    expect(styles).toContain(rule);
    // no other count or phrasing left
    for (const text of [viewer, styles])
      expect(text).not.toMatch(/past seven|two-word names|names past two words|7 or more choices/);
  });
});
