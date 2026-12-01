/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { QueryContext, StructureSelection } from '@molstar/model/model/structure/query';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import { StructureSelectionQueries as Q } from '@molstar/plugin/state/queries/structure/catalog';
import type { StructureSelectionQuery } from '@molstar/plugin/state/queries/structure/query';
import { Selection } from '../../features/selection/index.js';
import {
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { BuiltInKeywords } from '../keywords.js';
import type { StructTargetReader } from '../reader.js';
import type { Target } from '../types.js';

// v5's `StructureSelectionQueries` as keywords (plugin › Targets › Resolution): each keyword's atoms on a fixture are
// v5's query's, a query of the selection with the same selection as v5's current.

/** Every v5 query → its keyword; `current` is the `selection` form, not a keyword. */
const V5: Record<string, keyof typeof Q> = {
  all: 'all',
  polymer: 'polymer',
  trace: 'trace',
  backbone: 'backbone',
  sidechain: 'sidechain',
  'sidechain-with-trace': 'sidechainWithTrace',
  protein: 'protein',
  nucleic: 'nucleic',
  helix: 'helix',
  sheet: 'beta',
  water: 'water',
  ion: 'ion',
  lipid: 'lipid',
  branched: 'branched',
  ligand: 'ligand',
  'ligand-with-connected': 'ligandPlusConnected',
  'disulfide-bridge': 'disulfideBridges',
  'nos-bridge': 'nosBridges',
  'non-standard': 'nonStandardPolymer',
  coarse: 'coarse',
  ring: 'ring',
  'aromatic-ring': 'aromaticRing',
  surroundings: 'surroundings',
  'surrounding-ligands': 'surroundingLigands',
  'surrounding-atoms': 'surroundingAtoms',
  complement: 'complement',
  'covalently-bonded': 'covalentlyBonded',
  'covalently-or-metallic-bonded': 'covalentlyOrMetallicBonded',
  'bonded-component': 'covalentlyBondedComponent',
  'whole-residues': 'wholeResidues',
};
/** v5's hidden internal ones (its menus never show them), the current selection itself. */
const NotKeywords = [
  'current',
  'branchedPlusConnected',
  'branchedConnectedOnly',
  'ligandConnectedOnly',
  'connectedOnly',
];

let p: SceneTestPlugin;
const loaded: { ref: string; selection: string }[] = [];
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection] });
  loaded.push({ ref: (await load1cbs(p.engine)).structure, selection: 'ligand' });
  loaded.push({ ref: (await load1cbs(p.engine, '1crn', exampleCif('1crn.cif'))).structure, selection: 'A:3' });
  await p.settle();
});
afterAll(() => p.dispose());

const reader = () => p.plugin.targets as unknown as StructTargetReader;
const structureOf = (ref: string) => p.engine.state.data.cells.get(ref)!.obj!.data as Structure;
const atoms = (target: Target) => {
  const loci = reader().resolveLoci(target).loci;
  let n = 0;
  for (const l of loci.values()) n += StructureElement.Loci.size(l);
  return n;
};

/** v5's query on a structure, its current the selection there (as `getSelection` reads the selection manager's). */
async function v5Count(query: StructureSelectionQuery, structure: Structure, current: StructureElement.Loci) {
  await query.ensureCustomProperties?.(
    { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() },
    structure,
  );
  const currentSelection = StructureElement.Loci.isEmpty(current)
    ? StructureSelection.Empty(structure)
    : StructureSelection.Sequence(structure, [StructureElement.Loci.toStructure(current)]);
  const selection = compile<StructureSelection>(query.expression)(new QueryContext(structure, { currentSelection }));
  return StructureSelection.unionStructure(selection).elementCount;
}

describe("v5's selection queries are keywords", () => {
  it('every v5 query but the current selection and its hidden internal ones has a keyword', () => {
    const names = new Set(BuiltInKeywords.map((k) => k.name));
    for (const k of Object.keys(V5)) expect(names, k).toContain(k);
    expect([...Object.values(V5), ...NotKeywords].sort()).toEqual(Object.keys(Q).sort());
    // the queries of the selection are live keywords
    for (const k of BuiltInKeywords) expect(!!k.ofSelection, k.name).toBe(!!Q[V5[k.name]]?.referencesCurrent);
  });

  it("each keyword's atoms on 1CBS and 1CRN are v5's query's, the same selection as its current", async () => {
    let some = 0;
    for (const { ref, selection } of loaded) {
      await p.run('selection.set', {
        target: {
          structures: [ref],
          select: selection === 'ligand' ? { keyword: selection } : { address: selection },
        } as Target,
      });
      const current = reader()
        .resolveLoci({ structures: [ref], select: { selection: true } })
        .loci.get(ref)!;
      expect(StructureElement.Loci.size(current)).toBeGreaterThan(0);
      for (const [keyword, v5] of Object.entries(V5)) {
        const want = await v5Count(Q[v5], structureOf(ref), current);
        expect(atoms({ structures: [ref], select: { keyword } }), `${keyword} on ${ref}`).toBe(want);
        if (want) some += 1;
      }
      await p.run('selection.clear');
    }
    // not a sweep of empty answers: helices, sheets, rings, aromatic rings, disulfides, the ligand and its neighbors
    expect(some).toBeGreaterThan(40);
    const crn = loaded[1].ref;
    for (const k of ['helix', 'sheet', 'aromatic-ring', 'disulfide-bridge'])
      expect(atoms({ structures: [crn], select: { keyword: k } }), k).toBeGreaterThan(0);
    expect(atoms({ structures: [loaded[0].ref], select: { keyword: 'ligand-with-connected' } })).toBeGreaterThan(0);
  });

  it('read as words (any case and number, words apart); a query of the selection stored as the selection then', async () => {
    const read = (t: string) => reader().read(t).select;
    expect(read('Aromatic rings')).toEqual({ keyword: 'aromatic-ring' });
    expect(read('disulfide bridges')).toEqual({ keyword: 'disulfide-bridge' });
    expect(read('surroundings')).toEqual({ keyword: 'surroundings' });
    const [one] = loaded;
    await p.run('selection.set', { target: { structures: [one.ref], select: { keyword: 'ligand' } } as Target });
    const stored = reader().snapshot({ select: { keyword: 'surroundings' } });
    expect(stored.structures).toEqual([one.ref]);
    expect('expression' in stored.select).toBe(true);
    const live = atoms({ structures: [one.ref], select: { keyword: 'surroundings' } });
    await p.run('selection.clear');
    // the stored one keeps the selection it was read with; the live one has none now
    expect(atoms(stored)).toBe(live);
    expect(atoms({ structures: [one.ref], select: { keyword: 'surroundings' } })).toBe(0);
    expect(() => reader().snapshot({ select: { keyword: 'complement' } })).toThrow(
      expect.objectContaining({ code: 'struct.selection.empty' }),
    );
  });
});
