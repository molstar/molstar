/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's slots cut their items but keep a margin for a floating block's shadow (stage §2). Chrome drops an
// `overflow-clip-margin` whose value is a `calc()`, which the space tokens are, and cuts the shadow square: the margins
// are plain lengths (jsdom lays nothing out, so the sheet is read as text).

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { expect, it } from 'vitest';

it('every clip margin of the stage is a plain length', () => {
  const css = readFileSync(path.resolve(import.meta.dirname, '../stage.module.css'), 'utf8');
  const margins = [...css.matchAll(/^\s*overflow-clip-margin:\s*([^;]+);/gm)].map((m) => m[1]);
  expect(margins.length).toBeGreaterThan(0);
  for (const m of margins) expect(m).toMatch(/^\d+px$/);
});
