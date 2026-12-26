/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { QueryContext, StructureSelection } from '@molstar/model/model/structure/query';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { StructureSelectionQueries as Q } from '@molstar/engine/state/queries/structure/catalog';
import type { StructureSelectionQuery } from '@molstar/engine/state/queries/structure/query';
import { Selection } from '../../features/selection/index.js';
import {
  clearScene,
  exampleCif,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { BuiltInKeywords } from '../keywords.js';
import type { StructTargetReader } from '../reader.js';
import type { Target } from '../types.js';

// v5's `StructureSelectionQueries` as keywords (plugin › Targets › Resolution): each keyword's atoms on a fixture, read
// by a command (its async path: what a keyword reads attached first) before v5's query runs, on structures with no
// cartoon (nothing attached the secondary structure), are v5's query's; a query of the selection with the same
// selection as v5's current, each structure's own.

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
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
});

/** An mmCIF's structure as the engine's builders make it, nothing drawn (no cartoon: no secondary structure attached). */
async function loadBare(label: string, cif: string) {
  const engine = p.engine;
  const data = await engine.builders.data.rawData({ data: cif, label });
  const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await engine.builders.structure.createModel(trajectory);
  const structure = await engine.builders.structure.createStructure(model);
  await p.settle();
  return structure.ref;
}

const reader = () => p.plugin.targets as unknown as StructTargetReader;
const structureOf = (ref: string) => p.engine.state.data.cells.get(ref)!.obj!.data as Structure;
const atomsOf = (ref: string) =>
  (p.engine.state.data.cells.get(ref)?.obj?.data as Structure | undefined)?.elementCount ?? 0;
const liveAtoms = (target: Target) => {
  const out = new Map<string, number>();
  for (const [ref, l] of reader().resolveLoci(target).loci) out.set(ref, StructureElement.Loci.size(l));
  return out;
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
    // the queries of the selection are live keywords; what v5's query attaches first, the keyword's `ensure`
    for (const k of BuiltInKeywords) {
      expect(!!k.ofSelection, k.name).toBe(!!Q[V5[k.name]]?.referencesCurrent);
      expect(!!k.ensure, k.name).toBe(!!Q[V5[k.name]]?.ensureCustomProperties);
    }
  });

  it("each keyword's atoms, read by a command before v5's query runs, on 1CBS and 1CRN with no cartoon, are v5's", async () => {
    const loaded = [
      { ref: await loadBare('1cbs', exampleCif('1cbs_updated.cif')), selection: 'A:10-12' },
      { ref: await loadBare('1crn', exampleCif('1crn.cif')), selection: 'A:3' },
    ];
    let some = 0;
    for (const { ref, selection } of loaded) {
      // nothing attached the secondary structure: a keyword that needs it must attach it itself
      expect(SecondaryStructureProvider.get(structureOf(ref)).value).toBeUndefined();
      await p.run('selection.set', { target: { structures: [ref], select: { address: selection } } as Target });
      const current = reader()
        .resolveLoci({ structures: [ref], select: { selection: true } })
        .loci.get(ref)!;
      expect(StructureElement.Loci.size(current)).toBeGreaterThan(0);
      const got = new Map<string, number>();
      // first every keyword through `component.add` (a command: its async path), then v5's queries
      for (const keyword of Object.keys(V5)) {
        const r = await p.run<{ ref: string }>('component.add', {
          target: { structures: [ref], select: { keyword } } as Target,
        });
        got.set(keyword, atomsOf(r.data!.ref));
      }
      for (const [keyword, v5] of Object.entries(V5)) {
        const want = await v5Count(Q[v5], structureOf(ref), current);
        expect(got.get(keyword), `${keyword} on ${ref}`).toBe(want);
        if (want) some += 1;
      }
      await p.run('selection.clear');
    }
    // not a sweep of empty answers: helices, sheets, rings, aromatic rings, disulfides, the ligand and its neighbors
    expect(some).toBeGreaterThan(40);
  });

  it('`selection.set` attaches what helix and sheet read; a synchronous read sees what is attached', async () => {
    const crn = await loadBare('1crn', exampleCif('1crn.cif'));
    // synchronous (a command's check, hover, code's `resolveLoci`): nothing attached yet, so nothing
    expect(liveAtoms({ structures: [crn], select: { keyword: 'helix' } }).get(crn)).toBe(0);
    const r = await p.run<{ count: number }>('selection.set', { target: 'helix' });
    expect(r.data!.count).toBeGreaterThan(0);
    // attached now: the synchronous read agrees
    expect(liveAtoms({ structures: [crn], select: { keyword: 'helix' } }).get(crn)).toBe(r.data!.count);
  });

  it('coloring is as the first command: by the keyword, by an expression that reads what it reads', async () => {
    const helices = MS.struct.generator.atomGroups({
      'residue-test': MS.core.flags.hasAny([
        MS.ammp('secondaryStructureFlags'),
        MS.struct.type.secondaryStructureFlags(['helix']),
      ]),
    });
    for (const target of ['helix', { select: { expression: helices } }]) {
      const crn = await loadBare('1crn', exampleCif('1crn.cif'));
      expect(liveAtoms({ structures: [crn], select: { keyword: 'helix' } }).get(crn)).toBe(0);
      await p.run('representation.color', { target, color: 0xff0000 });
      expect(p.models.looks.layers(crn).value.map((l) => l.matches)).toEqual(['some']);
      await clearScene(p.engine);
    }
  });

  it('a query of the selection over two structures: each structure stored over its own selection, as live', async () => {
    const a = await loadBare('1cbs', exampleCif('1cbs_updated.cif'));
    const b = await loadBare('1cbs-2', exampleCif('1cbs_updated.cif'));
    await p.run('selection.set', { target: { structures: [a], select: { address: 'A:10' } } as Target });
    await p.run('selection.add', { target: { structures: [b], select: { address: 'A:100' } } as Target });
    const live = liveAtoms({ select: { keyword: 'whole-residues' } });
    expect(live.get(a)).toBeGreaterThan(0);
    expect(live.get(b)).toBeGreaterThan(0);
    // a layer's query (`asQuery`): one per structure
    const q = reader().asQuery({ select: { keyword: 'whole-residues' } });
    expect([...q.per!.keys()].sort()).toEqual([a, b].sort());
    for (const [ref, t] of q.per!) expect(liveAtoms(t).get(ref)).toBe(live.get(ref));
    // a component: one per structure, each its own selection's residues
    const r = await p.run<{ ref: string }>('component.add', { target: 'whole-residues' });
    const components = [a, b].map(
      (s) => p.models.scene.children(s, 'components').value.find((c) => atomsOf(c.id) > 0)!.id,
    );
    expect(components).toContain(r.data!.ref);
    expect(components.map(atomsOf)).toEqual([live.get(a), live.get(b)]);
    // a stored target naming none, its selection in two structures: each one's own, never both's atoms in one
    const { structures, select } = reader().snapshot({ select: { keyword: 'whole-residues' } });
    expect([...(structures as string[])].sort()).toEqual([a, b].sort());
    expect(Object.keys((select as { per: object }).per).sort()).toEqual([a, b].sort());
    expect([...liveAtoms({ structures, select })]).toEqual([...live]);
  });

  it('read as words (any case and number, words apart); a query of the selection stored as the selection then', async () => {
    const read = (t: string) => reader().read(t).select;
    expect(read('Aromatic rings')).toEqual({ keyword: 'aromatic-ring' });
    expect(read('disulfide bridges')).toEqual({ keyword: 'disulfide-bridge' });
    expect(read('surroundings')).toEqual({ keyword: 'surroundings' });
    const one = await loadBare('1cbs', exampleCif('1cbs_updated.cif'));
    await p.run('selection.set', { target: { structures: [one], select: { keyword: 'ligand' } } as Target });
    const stored = reader().snapshot({ select: { keyword: 'surroundings' } });
    expect(stored.structures).toEqual([one]);
    expect('expression' in stored.select).toBe(true);
    const live = liveAtoms({ structures: [one], select: { keyword: 'surroundings' } }).get(one);
    await p.run('selection.clear');
    // the stored one keeps the selection it was read with; the live one has none now
    expect(liveAtoms(stored).get(one)).toBe(live);
    expect(liveAtoms({ structures: [one], select: { keyword: 'surroundings' } }).get(one)).toBe(0);
    expect(() => reader().snapshot({ select: { keyword: 'complement' } })).toThrow(
      expect.objectContaining({ code: 'struct.selection.empty' }),
    );
  });
});
