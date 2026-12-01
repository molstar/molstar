/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's hover on a row standing for a chain's 60 copies (plugin › Sequence, Link): `lociOfTarget` makes the copies'
// indices once and shares them, the output's own objects only (the Loci and an element a copy), never a list and a sort
// a copy. By hand, never in CI: `pnpm -C packages/struct/plugin test:perf`.

import { measureBytesPerStep } from '@molstar/test-harness/alloc';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { location, structureFacts } from '@molstar/seqx-viewer/headless';
import { afterAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { buildLinkTable, DescribedComplex, lociOfTarget } from '../describe.js';
import { Sequence } from '../index.js';
import { assemblyCif } from './copies.js';

let p: StructPlugin | undefined;
afterAll(() => p?.dispose());

describe('the link on a copies row', () => {
  it('a residue hovered on 60 copies: the output only, not a list and a sort a copy', async () => {
    p = await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] });
    const r = await p.api.data.loadData({ data: assemblyCif(60), format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    await p.commands.run('structure.set-assembly', { structure: r.value.structures[0], assembly: '1' });
    await p.settle();
    const ref = p.models.sequence.structure.value!;
    const structure = p.models.scene.structureData(ref) as Structure;
    const v = p.models.sequence.current!;
    const model = v.spec.model.value;
    const facts = structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
    const table = buildLinkTable(structure, facts);
    const at = [location({ parts: [{ system: '/data/structure/u0', ranges: [5, 6] }] })];
    expect(lociOfTarget(table, at[0])?.elements).toHaveLength(60);
    const alloc = measureBytesPerStep(() => void lociOfTarget(table, at[0]), { maxWarmSteps: 8_000 });
    // the Loci, its 60 elements and their array, one index set: about 5 KB (a list and a sort a copy: 24 KB)
    expect(alloc.bytesPerStep).toBeLessThan(6_000);
  });
});
