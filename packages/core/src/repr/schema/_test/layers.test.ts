/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `repr`'s imports go one way (_spec/README.md, Imports go one way): every relative import of a folder's sources (tests
// aside) lands in the folder itself or in one it may import, so a counter or a helper a lower folder needs lives there.

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { dirname, join, relative, resolve, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';

const Repr = resolve(dirname(fileURLToPath(import.meta.url)), '../..');

/** What each folder may import inside `repr` besides itself (`patch.ts` is `patch/`'s entry). */
const Allowed: Record<string, readonly string[]> = {
  tree: [],
  schema: ['tree'],
  builder: ['tree', 'schema'],
  patch: ['tree', 'schema'],
  def: ['tree', 'schema', 'patch'],
  codec: ['tree', 'schema'],
  codecs: ['tree', 'schema', 'codec'],
};

/** The folder a path in `repr` is in (`patch.ts` is `patch`'s). */
const folderOf = (path: string): string => {
  const head = relative(Repr, path).split(sep)[0];
  return head === 'patch.ts' ? 'patch' : head;
};

function sources(dir: string, out: string[] = []): string[] {
  for (const name of readdirSync(dir)) {
    const p = join(dir, name);
    if (statSync(p).isDirectory()) {
      if (name !== '_test' && name !== '_spec') sources(p, out);
    } else if (name.endsWith('.ts')) out.push(p);
  }
  return out;
}

describe('repr: imports go one way', () => {
  it('imports no folder above its own', () => {
    const wrong: string[] = [];
    for (const file of sources(Repr)) {
      const from = folderOf(file);
      const allowed = Allowed[from];
      if (!allowed) continue;
      for (const m of readFileSync(file, 'utf8').matchAll(/from '(\.[^']+)'/g)) {
        const target = resolve(dirname(file), m[1]);
        if (relative(Repr, target).startsWith('..')) continue;
        const to = folderOf(target);
        if (to !== from && !allowed.includes(to)) wrong.push(`${relative(Repr, file)} -> ${m[1]}`);
      }
    }
    expect(wrong).toEqual([]);
  });
});
