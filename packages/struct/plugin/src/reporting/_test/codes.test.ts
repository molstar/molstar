/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readdirSync, readFileSync } from 'node:fs';
import { join, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { beforeAll, describe, expect, it } from 'vitest';
import { loadCodeCatalog, StructCodeCatalog } from '../codes.js';

// The catalog (plugin › Codes): every code the sources raise is cataloged, every row is raised by a test, and the
// spec lists every row.
const src = fileURLToPath(new URL('../../', import.meta.url));
const spec = readFileSync(fileURLToPath(new URL('../../../_spec/README.md', import.meta.url)), 'utf8');

function files(dir: string, out: string[] = []): string[] {
  for (const e of readdirSync(dir, { withFileTypes: true })) {
    const p = join(dir, e.name);
    if (e.isDirectory()) files(p, out);
    // with `/` on every platform: the filters below match `/_test/` (Windows joins with `\`)
    else if (p.endsWith('.ts')) out.push(p.split(sep).join('/'));
  }
  return out;
}

const Code = /['`](struct\.[a-z0-9-]+(?:\.[a-z0-9-]+)+)['`]/g;
const all = files(src);
const codesIn = (paths: readonly string[]) =>
  new Set(paths.flatMap((p) => [...readFileSync(p, 'utf8').matchAll(Code)].map((m) => m[1])));

describe('the code catalog', () => {
  beforeAll(loadCodeCatalog);

  it('every code the sources raise is in the catalog', () => {
    const raised = codesIn(
      all.filter(
        (p) => !p.includes('/_test/') && !p.endsWith('/reporting/codes.ts') && !p.includes('/reporting/catalog/'),
      ),
    );
    expect([...raised].filter((c) => !(c in StructCodeCatalog))).toEqual([]);
  });

  it('every catalog row is asserted by a test (an expected `code:`, `toBe`, `toContain` or `===` of it)', () => {
    const Asserted = /(?:code: |toBe\(|toContain\(|=== )'(struct\.[a-z0-9-]+(?:\.[a-z0-9-]+)+)'/g;
    const asserted = new Set(
      all
        .filter((p) => p.includes('/_test/') && !p.endsWith('/codes.test.ts'))
        .flatMap((p) => [...readFileSync(p, 'utf8').matchAll(Asserted)].map((m) => m[1])),
    );
    expect(Object.keys(StructCodeCatalog).filter((c) => !asserted.has(c))).toEqual([]);
  });

  it('the spec lists every row, and every code the spec names is in the catalog', () => {
    expect(Object.keys(StructCodeCatalog).filter((c) => !spec.includes(`\`${c}\``))).toEqual([]);
    const named = new Set([...spec.matchAll(/`(struct\.[a-z0-9-]+(?:\.[a-z0-9-]+)+)`/g)].map((m) => m[1]));
    expect([...named].filter((c) => !(c in StructCodeCatalog))).toEqual([]);
  });
});
