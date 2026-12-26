/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../languages.js';

// The documentation's VMD page is true: its table's counts, what it says is not read, and what to write instead. The
// language itself is counted in model's `script/_test/vmd-counts.test.ts`.

const page = readFileSync(
  new URL('../../../../../../apps/docs/src/content/docs/v6/library/vmd-selections.md', import.meta.url),
  'utf8',
);

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages] });
  await load1cbs(p.engine);
  await p.settle();
});
afterAll(() => p.dispose());

const count = (query: string) => {
  const c = p.plugin.targets.resolve({ select: { query, language: 'vmd' } } as never).count;
  return [c.atoms, c.residues];
};
const refused = (query: string): string => {
  try {
    count(query);
  } catch (e) {
    return (e as Error).message;
  }
  return 'read';
};

describe('the documentation page', () => {
  it('its counts are what the selections give', () => {
    const rows = [...page.matchAll(/^\| `([^`]+)` +\|[^|]+\| +(\d+) +\| +(\d+) +\|$/gm)];
    expect(rows.length).toBeGreaterThan(20);
    expect(rows.map(([, text]) => [text, ...count(text)])).toEqual(rows.map(([, text, a, r]) => [text, +a, +r]));
  });

  it('what it says is not read is not, and what to write instead is', () => {
    const rows = [...page.matchAll(/^\| `([^`]+)` +\| `([^`]+)` +\|$/gm)];
    expect(rows.length).toBeGreaterThan(5);
    for (const [, wrong, instead] of rows) {
      expect(refused(wrong)).not.toBe('read');
      expect([instead, refused(instead)]).toEqual([instead, 'read']);
    }
  });
});
