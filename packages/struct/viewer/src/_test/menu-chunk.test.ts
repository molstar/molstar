/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join, relative } from 'node:path';
import { describe, expect, it } from 'vitest';

// The command menu's view is a chunk loaded at the first open (viewer › Command menu): no module of the viewer imports
// `@molstar/ui`'s command menu (its code or its CSS) statically, so the app's start carries none of it.

const src = join(import.meta.dirname, '..');

function files(dir: string): string[] {
  return readdirSync(dir).flatMap((n) => {
    const p = join(dir, n);
    if (statSync(p).isDirectory()) return n === '_test' ? [] : files(p);
    return /\.tsx?$/.test(n) ? [p] : [];
  });
}

describe("the menu's chunk", () => {
  it('no viewer module imports the command menu statically (types and the dynamic import only)', () => {
    const static_ = files(src).filter((f) =>
      /^import (?!type )[^;]*['"]@molstar\/ui\/components\/command-menu\//m.test(readFileSync(f, 'utf8')),
    );
    expect(static_.map((f) => relative(src, f))).toEqual([]);
  });
});

describe("the default composition's chunk", () => {
  it('no viewer module takes a value from it statically: its code would be in the start of every composition', () => {
    const values = (f: string) =>
      [
        ...readFileSync(f, 'utf8').matchAll(
          /^(?:import|export) (?!type )([^;]*?) from '@molstar\/struct-plugin\/default'/gm,
        ),
      ]
        .flatMap((m) => m[1].replace(/[{}]/g, '').split(','))
        .map((n) => n.trim())
        .filter((n) => n && !n.startsWith('type '));
    expect(files(src).flatMap((f) => values(f).map((n) => `${relative(src, f)}: ${n}`))).toEqual([]);
  });
});
