/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium
// `config.sequence.syncLimits.residues` measured (plugin › Sequence, Link): a structure of 50,000 polymer residues
// (20 chains of 2,500, one atom each, generated), its description, its link table built once and a hover's lookups
// both ways. Run: `pnpm test:medium packages/struct/plugin/src/features/sequence --silent=false` (it prints them).

import { OrderedSet } from '@molstar/core/data/int';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { location, structureFacts } from '@molstar/seqx-viewer/headless';
import { afterAll, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPlugin } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import {
  buildLinkTable,
  DescribedComplex,
  describeStructure,
  LinkTableCounts,
  lociOfTarget,
  targetOfLoci,
} from '../describe.js';
import { Sequence } from '../index.js';

const Chains = 20;
const PerChain = 2_500;

/** A PDB of `Chains` chains of `PerChain` alanine CA atoms, 3.8 Å apart. */
function bigPdb(): Uint8Array {
  const lines: string[] = [];
  let serial = 0;
  for (let c = 0; c < Chains; c++) {
    const chain = String.fromCharCode(65 + c);
    for (let r = 1; r <= PerChain; r++) {
      serial++;
      const x = (r * 3.8).toFixed(3).padStart(8);
      const y = (c * 10).toFixed(3).padStart(8);
      lines.push(
        `ATOM  ${String(serial).padStart(5)}  CA  ALA ${chain}${String(r).padStart(4)}    ${x}${y}   0.000  1.00  0.00           C`,
      );
    }
    lines.push('TER');
  }
  lines.push('END');
  return new TextEncoder().encode(lines.join('\n'));
}

const ms = (f: () => void, n = 1) => {
  const t0 = performance.now();
  for (let i = 0; i < n; i++) f();
  return (performance.now() - t0) / n;
};

let p: StructPlugin | undefined;
afterAll(async () => {
  await p?.dispose();
});

describe('the size gate at 50,000 residues', () => {
  it('a 50,000-residue structure links per residue; the table is built once; a hover looks up in µs', async () => {
    p = await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] });
    const r = await p.commands.run('data.load-files', { files: [{ name: 'big.pdb', bytes: bigPdb() }] });
    expect(r.ok).toBe(true);
    await p.settle();
    const ref = (r.value as LoadResult).structures[0];
    const structure = p.models.scene.structureData(ref) as Structure;
    expect(structure.polymerResidueCount).toBe(Chains * PerChain);
    // at the limit, not past it: per residue
    expect(p.models.sequence.wholeChains.value).toBe(false);
    const v = p.models.sequence.current!;
    const model = v.spec.model.value;
    const facts = structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
    expect(facts.units).toHaveLength(Chains);

    const describe = ms(() => void describeStructure(structure, 'big'));
    const built = LinkTableCounts.built;
    let table = buildLinkTable(structure, facts);
    const build = ms(() => (table = buildLinkTable(structure, facts)), 3);
    expect(LinkTableCounts.built - built).toBe(4);
    // a hover's lookups: one residue of the last chain each way
    const u = structure.units[Chains - 1];
    const atom = StructureElement.Loci(structure, [{ unit: u, indices: OrderedSet.ofSingleton(1234 as UnitIndex) }]);
    const out = ms(() => void targetOfLoci(table, atom), 1000);
    const t = targetOfLoci(table, atom)!;
    expect([...t.parts[0].ranges]).toEqual([1234, 1235]);
    const back = location({ parts: [{ system: t.parts[0].system, ranges: [1234, 1235] }] });
    const into = ms(() => void lociOfTarget(table, back), 1000);
    expect(StructureElement.Loci.size(lociOfTarget(table, back)!)).toBe(1);
    console.info(
      `sequence size gate, 50,000 residues: describe ${describe.toFixed(1)} ms, table ${build.toFixed(1)} ms, ` +
        `hover 3D→band ${(out * 1000).toFixed(1)} µs, band→3D ${(into * 1000).toFixed(1)} µs`,
    );
  });
});
