/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { QueryContext, StructureSelection } from '@molstar/model/model/structure/query';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import { BuiltInKeywords } from '../keywords.js';

// The `hydrogens` keyword takes every hydrogen isotope (H, D, T): `properties.md` §2 of @molstar/model.

const Fixture = new URL('../../../../../../data/examples/3cwh-xul-glu181.cif', import.meta.url);

describe('the hydrogens keyword', () => {
  it('selects D as well as H (3CWH: 5 H, 10 D)', async () => {
    const parsed = await CIF.parseText(readFileSync(Fixture, 'utf8')).run();
    if (parsed.isError) throw new Error(parsed.message);
    const structure = Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0]).run()).representative);
    const keyword = BuiltInKeywords.find((k) => k.name === 'hydrogens')!;
    const selection = compile<StructureSelection>(keyword.expression as string)(new QueryContext(structure));
    expect(StructureSelection.unionStructure(selection).elementCount).toBe(15);
  });
});
