/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join, relative, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

// A story file exports only stories: Storybook takes every named export of a `*.stories.ts(x)` for a story, so a
// helper exported there (a bench a test imports) draws as a broken story. A helper lives in a file of its own beside
// the stories; a named export that is no story is named in the meta's `excludeStories`.

const src = resolve(process.cwd(), 'packages/ui/src');

function walk(dir: string, out: string[] = []): string[] {
  for (const name of readdirSync(dir)) {
    if (name === 'node_modules') continue;
    const p = join(dir, name);
    if (statSync(p).isDirectory()) walk(p, out);
    else if (/\.stories\.tsx?$/.test(name)) out.push(p);
  }
  return out;
}

/** The source without comments and strings (so a word in a doc comment is not an export). */
function code(text: string): string {
  return text
    .replace(/\/\*[\s\S]*?\*\//g, '')
    .replace(/\/\/.*$/gm, '')
    .replace(/'(?:[^'\\\n]|\\.)*'|"(?:[^"\\\n]|\\.)*"|`(?:[^`\\]|\\.)*`/g, "''");
}

/** The names the meta's `excludeStories` lists (its strings), or its pattern. */
function excluded(text: string): (name: string) => boolean {
  const list = /excludeStories\s*:\s*\[([^\]]*)\]/.exec(text);
  if (list) {
    const names = new Set([...list[1].matchAll(/['"]([^'"]+)['"]/g)].map((m) => m[1]));
    return (name) => names.has(name);
  }
  const pattern = /excludeStories\s*:\s*\/((?:[^/\\\n]|\\.)+)\/([a-z]*)/.exec(text);
  if (pattern) {
    const re = new RegExp(pattern[1], pattern[2]);
    return (name) => re.test(name);
  }
  return () => false;
}

/** The named exports that are no story: a function, a class, a lowercase `const`, a re-export's value names. */
function notStories(text: string): string[] {
  const body = code(text);
  const out: string[] = [];
  for (const m of body.matchAll(/^export\s+(?:async\s+)?function\s*\*?\s*([\w$]+)/gm)) out.push(m[1]);
  for (const m of body.matchAll(/^export\s+(?:abstract\s+)?class\s+([\w$]+)/gm)) out.push(m[1]);
  for (const m of body.matchAll(/^export\s+(?:const|let|var)\s+([a-z_$][\w$]*)/gm)) out.push(m[1]);
  for (const m of body.matchAll(/^export\s*\{([^}]*)\}/gm))
    for (const part of m[1].split(',')) {
      const name = part.trim();
      if (!name || name.startsWith('type ')) continue;
      out.push(
        name
          .split(/\s+as\s+/)
          .at(-1)!
          .trim(),
      );
    }
  const skip = excluded(text);
  return out.filter((n) => n !== 'default' && !skip(n));
}

const files = walk(src);

describe('a story file exports only stories', () => {
  it('finds the story files', () => {
    expect(files.length).toBeGreaterThan(20);
  });

  it('catches a helper export (positive control), not a story, a type or a comment', () => {
    expect(notStories('export function Bench() {}\nexport const Default: StoryObj = {};')).toEqual(['Bench']);
    expect(notStories('export class Model {}')).toEqual(['Model']);
    expect(notStories('export const demo = () => 1;')).toEqual(['demo']);
    expect(notStories('const a = 1;\nexport { a, type B, c as D };')).toEqual(['a', 'D']);
    expect(notStories('export const Wide = splitStory({});\nexport interface P {}\nexport type T = 1;')).toEqual([]);
    expect(notStories('// export function inComment() {}\nexport default meta;')).toEqual([]);
    expect(notStories("const meta = { excludeStories: ['Bench'] };\nexport function Bench() {}")).toEqual([]);
    expect(notStories('const meta = { excludeStories: /Bench$/ };\nexport function CrumbBench() {}')).toEqual([]);
  });

  it('every story file of the package', () => {
    const found = files
      .map((f) => ({ file: relative(src, f), names: notStories(readFileSync(f, 'utf8')) }))
      .filter((x) => x.names.length)
      .map((x) => `${x.file}: ${x.names.join(', ')}`);
    expect(found).toEqual([]);
  });
});
