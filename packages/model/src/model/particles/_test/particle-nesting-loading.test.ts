/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { dirname, join, relative, resolve, sep } from 'node:path';
import { describe, expect, it } from 'vitest';

// Every loci names the particle list, so what the list imports is in every program (model.md, Nested lists).

const src = join(import.meta.dirname, '../../..');

/** The modules of this package a module reaches by value imports. */
function reached(entry: string, seen = new Set<string>()) {
  if (seen.has(entry)) return seen;
  seen.add(entry);
  const text = readFileSync(entry, 'utf8');
  for (const m of text.matchAll(/^(?:import|export) (?!type )[^;]*?from '([^']+)'/gm)) {
    const inner = m[0].match(/\{([^}]*)\}/)?.[1];
    if (inner?.split(',').every((n) => !n.trim() || n.trim().startsWith('type '))) continue;
    if (m[1].startsWith('.')) reached(resolve(dirname(entry), m[1].replace(/\.js$/, '.ts')), seen);
    else if (m[1].startsWith('@molstar/model/')) reached(join(src, `${m[1].slice('@molstar/model/'.length)}.ts`), seen);
  }
  return seen;
}

describe('a particle list', () => {
  it('does not reach the nesting and tile code', () => {
    const names = [...reached(join(src, 'model/loci.ts'))].map((f) => relative(src, f).split(sep).join('/'));
    expect(names).toContain('model/particles/particle-list.ts');
    expect(names.filter((n) => /particle-(nesting|tile)/.test(n))).toEqual([]);
  });
});
