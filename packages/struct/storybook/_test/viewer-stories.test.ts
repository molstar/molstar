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

  // Storybook draws every runtime export of a story file as a story: a helper exported from one is a broken story
  it('a story file exports only stories (its meta and capitalised stories; helpers in files of their own)', () => {
    const root = join(import.meta.dirname, '..', 'src', '_stories');
    const files = readdirSync(root, { recursive: true, encoding: 'utf8' }).filter((f) => f.endsWith('.stories.tsx'));
    expect(files.length).toBeGreaterThan(0);
    const strays = files.flatMap((f) =>
      readFileSync(join(root, f), 'utf8')
        .split('\n')
        .filter((l) => /^export\s/.test(l) && !/^export (default |const [A-Z]|type |interface )/.test(l))
        .map((l) => `${f}: ${l}`),
    );
    expect(strays).toEqual([]);
  });
});
