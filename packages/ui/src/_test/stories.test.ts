// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';

// A story file exports only stories: Storybook draws every runtime export of a `*.stories.ts(x)` as a story, so a
// helper exported there (a bench a test imports) is a broken story. A helper lives in a file of its own beside the
// stories; an export that is no story is named in the meta's `excludeStories`. The exports are read from the modules,
// which import in seconds (medium); the quick representative reads the sources for exports that are never a story
// object.

const root = join(import.meta.dirname, '..');
const files = readdirSync(root, { recursive: true, encoding: 'utf8' }).filter((f) => /\.stories\.tsx?$/.test(f));

/** The source's lines outside comments (a line in a block comment or after `//` at its start is none). */
function codeLines(text: string): string[] {
  const out: string[] = [];
  let inBlock = false;
  for (const line of text.split('\n')) {
    const t = line.trim();
    if (inBlock) {
      if (t.includes('*/')) inBlock = false;
      continue;
    }
    if (t.startsWith('/*')) {
      inBlock = !t.includes('*/');
      continue;
    }
    if (t.startsWith('//')) continue;
    out.push(line);
  }
  return out;
}

/**
 * The exports a source shows are never a story object: a function, a class, a `let` or `var`, an enum, a re-export, a
 * lowercase or ALL_CAPS `const`. None when its meta has an `excludeStories` (the medium check reads it).
 */
function strays(text: string): string[] {
  const lines = codeLines(text);
  if (lines.some((l) => /\bexcludeStories\s*:/.test(l))) return [];
  return lines.filter(
    (l) =>
      /^export\s+(async\s|function\b|abstract\s|class\b|let\b|var\b|enum\b|const\s+enum\b|\{|\*)/.test(l) ||
      /^export\s+const\s+([a-z_$][\w$]*|[A-Z][A-Z0-9_]+)\s*[:=]/.test(l),
  );
}

describe('a story file exports only stories', () => {
  it('catches what is never a story (positive control), not a story, a type or a comment', () => {
    expect(strays('export function Bench() {}\nexport const Default: StoryObj = {};')).toHaveLength(1);
    expect(strays('export class Model {}')).toHaveLength(1);
    expect(strays('export const demo = () => 1;')).toHaveLength(1);
    expect(strays('export const MAX_ROWS = 4;')).toHaveLength(1);
    expect(strays('export enum Kind { A }')).toHaveLength(1);
    expect(strays("export * from './bench.js';")).toHaveLength(1);
    expect(strays('const a = 1;\nexport { a };')).toHaveLength(1);
    expect(strays('export const Wide = splitStory({});\nexport interface P {}\nexport type T = 1;')).toEqual([]);
    expect(strays('// export function inComment() {}\n/*\nexport class InBlock {}\n*/\nexport default meta;')).toEqual(
      [],
    );
    expect(strays("// excludeStories: ['Bench']\nexport function Bench() {}")).toHaveLength(1);
    expect(strays("const meta = { excludeStories: ['Bench'] };\nexport function Bench() {}")).toEqual([]);
  });

  it('no story file of the package exports what is never a story', () => {
    expect(files.length).toBeGreaterThan(20);
    const found = files.flatMap((f) => strays(readFileSync(join(root, f), 'utf8')).map((l) => `${f}: ${l}`));
    expect(found).toEqual([]);
  });

  it('every story file exports its meta and story objects only, or what its excludeStories names', {
    tags: ['medium'],
  }, async () => {
    // written as is: Vite replaces the call (its type declared below)
    const modules = import.meta.glob<Record<string, unknown>>('../**/*.stories.{ts,tsx}');
    expect(Object.keys(modules).length).toBe(files.length);
    const found: string[] = [];
    for (const [name, load] of Object.entries(modules)) {
      const mod = await load();
      if (!isPlain(mod.default)) {
        found.push(`${name}: default (no meta)`);
        continue;
      }
      const excluded = excludes(mod.default.excludeStories);
      for (const [key, value] of Object.entries(mod)) {
        if (key !== 'default' && !excluded(key) && !isStory(value)) found.push(`${name}: ${key}`);
      }
    }
    expect(found).toEqual([]);
  });
});

/** The meta's `excludeStories`: names, or a pattern. */
function excludes(by: unknown): (name: string) => boolean {
  if (Array.isArray(by)) return (name) => by.includes(name);
  if (by instanceof RegExp) return (name) => by.test(name);
  return () => false;
}

/** CSF's story annotations: what a story object may hold. */
const StoryKeys = new Set([
  'args',
  'argTypes',
  'beforeEach',
  'decorators',
  'globals',
  'loaders',
  'name',
  'parameters',
  'play',
  'render',
  'storyName',
  'tags',
]);

const isPlain = (v: unknown): v is Record<string, unknown> =>
  typeof v === 'object' && v !== null && Object.getPrototypeOf(v) === Object.prototype;

const isStory = (v: unknown) => isPlain(v) && Object.keys(v).every((k) => StoryKeys.has(k));

// Vite's `import.meta.glob` (the package's types leave Vite's client types out)
declare global {
  interface ImportMeta {
    glob<T>(pattern: string): Record<string, () => Promise<T>>;
  }
}
