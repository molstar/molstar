/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { globSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { expect, it } from 'vitest';

// dom §4: a source names its JSX itself, so an app of another JSX (React's) can bundle the library from its sources.
it("every source with JSX says it is this runtime's", () => {
  const src = resolve(import.meta.dirname, '../..');
  const files = globSync('**/*.tsx', { cwd: src }).filter((f) => !/_test|_stories/.test(f));
  expect(files.length).toBeGreaterThan(50);
  expect(files.filter((f) => !readFileSync(join(src, f), 'utf8').includes('@jsxImportSource @molstar/ui/dom'))).toEqual(
    [],
  );
});
