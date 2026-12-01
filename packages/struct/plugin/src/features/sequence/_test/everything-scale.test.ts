/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { structureFacts, type SeqViewer } from '@molstar/seqx-viewer/headless';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { afterEach, expect } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { buildLinkTable, DescribedComplex } from '../describe.js';
import { Sequence } from '../index.js';

// Everything in the band at scale (plugin › Sequence, Band): a polymer chain, its ligands and its water, each ligand
// and each water chain a unit of its own; the link table joins them by chain from one listing of the structure's
// non-polymer units, never a walk of them per unit.

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** One residue of protein, `n` heme chains and `n` single-water chains, each its own chain. */
function crowded(n: number) {
  const cols = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
    .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
    .map((c) => `_atom_site.${c}`);
  const lines = [
    'data_CROWD',
    '_entry.id CROWD',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'protein'",
    "2 non-polymer 'HEME'",
    "3 water 'water'",
    'loop_',
    ...cols,
    'ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0 A 1 1',
  ];
  for (let i = 0; i < n; i++) {
    lines.push(`HETATM ${2 + 2 * i} FE FE HEM L${i} 2 . ${i % 50}.0 ${Math.floor(i / 50)}.0 5.0 L${i} ${i + 1} 1`);
    lines.push(`HETATM ${3 + 2 * i} O O HOH W${i} 3 . ${i % 50}.0 ${Math.floor(i / 50)}.0 9.0 W${i} ${i + 1} 1`);
  }
  return `${lines.join('\n')}\n`;
}

itWithin(
  'a structure of thousands of ligand and water chains links in time: every chip joined once',
  async (within) => {
    const n = isBounded(within) ? 2000 : 300;
    p = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
    const r = await p.api.data.loadData({ data: crowded(n), format: 'mmcif' });
    if (!r.ok) throw new Error(r.message);
    const ref = (r.value as LoadResult).structures[0];
    await p.settle();
    await p.api.sequence.setEverything({ on: true });
    await p.settle();
    const v = p.models.sequence.current as SeqViewer;
    const model = v.spec.model.value;
    const facts = structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
    const others = facts.units.filter((u) => u.kind !== 'polymer');
    // the engine puts the waters of every chain in one unit: n hemes and that one
    expect(others).toHaveLength(n + 1);
    const structure = p.models.scene.structureData(ref)!;
    const t0 = performance.now();
    const table = await within(1500, () => buildLinkTable(structure, facts));
    if (isBounded(within))
      process.stdout.write(
        `band link table of ${n} ligand and ${n} water chains: ${(performance.now() - t0).toFixed(1)} ms\n`,
      );
    expect(table.byUnit.size).toBe(n + 2);
  },
  60_000,
);
