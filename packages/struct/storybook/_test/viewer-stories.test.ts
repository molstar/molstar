// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { viewerHostStyle } from '../src/_stories/support/viewer-host.js';

// The built viewer's stories: a phone-sized story never wider than its pane, so the stage's right edge (its toolbar)
// stays in view at 375 px; a story file exports only stories.

describe("the viewer's stories", () => {
  it('the box is the size played at, capped at the pane', () => {
    expect(viewerHostStyle({ width: '390px', height: '844px' })).toContain('max-width: 100%');
    expect(viewerHostStyle({})).toMatch(/width: 100%;.*max-width: 100%/);
  });

  // Storybook draws every runtime export of a story file (what its config loads: `src/**/*.stories.(ts|tsx)`) as a
  // story: a helper exported from one is a broken story. Every export but the default (the meta) must be a story
  // object: read from the modules, which import in over a second (medium); the quick representative reads the sources
  // for exports that are never a story object (a function, a class, a `let`, a re-export).
  it('no story file exports a function, a class, a `let` or a re-export', () => {
    const root = join(import.meta.dirname, '..', 'src');
    const files = readdirSync(root, { recursive: true, encoding: 'utf8' }).filter((f) => /\.stories\.tsx?$/.test(f));
    expect(files.length).toBeGreaterThan(0);
    const strays = files.flatMap((f) =>
      readFileSync(join(root, f), 'utf8')
        .split('\n')
        .filter((l) => /^export\s+(async\s|function|class|let|var|\{|\*|enum)/.test(l))
        .map((l) => `${f}: ${l}`),
    );
    expect(strays).toEqual([]);
  });

  it('every story file exports only its meta and story objects (helpers in files of their own)', {
    tags: ['medium'],
  }, async () => {
    const modules = import.meta.glob<Record<string, unknown>>('../src/**/*.stories.{ts,tsx}');
    expect(Object.keys(modules).length).toBeGreaterThan(0);
    expect(await straysOf(modules)).toEqual([]);
  });
});

/** The exports of story modules that Storybook would draw as broken stories: not the meta, not a story object. */
async function straysOf(modules: Record<string, () => Promise<Record<string, unknown>>>): Promise<string[]> {
  const strays: string[] = [];
  for (const [name, load] of Object.entries(modules)) {
    const mod = await load();
    if (!isPlain(mod.default)) strays.push(`${name}: default (no meta)`);
    for (const [key, value] of Object.entries(mod)) {
      if (key !== 'default' && !isStory(value)) strays.push(`${name}: ${key}`);
    }
  }
  return strays;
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
