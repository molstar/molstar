/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { anchorOf, blocksOf, commandsIn, guideProblems, importsOf } from '../guides.mjs';

describe('what a guide names', () => {
  it('is read from its blocks of code', () => {
    const text =
      "a\n\n```ts\nimport { type A, b as c } from '@molstar/x/y';\nimport '@molstar/z';\n```\n\n```sh\nimport no\n```\n";
    const [block, ...more] = blocksOf(text);
    expect([block.line, more]).toEqual([4, []]);
    expect(importsOf(block.code)).toEqual([
      { from: '@molstar/x/y', names: ['A', 'b'] },
      { from: '@molstar/z', names: [] },
    ]);
  });

  it('a heading has the site’s anchor, a table and a stub their commands', () => {
    expect(anchorOf('Struct\\*, the `v6` [viewer](/x/)')).toBe('struct-the-v6-viewer');
    expect(commandsIn("  'a.b-c': Cmd<{}>;\n  'd.e'?: 1;\n        id: 'script.run',\n")).toEqual([
      'a.b-c',
      'd.e',
      'script.run',
    ]);
  });

  it('is there', () => {
    expect(guideProblems(path.resolve(import.meta.dirname, '../../..'))).toEqual([]);
  });
});
