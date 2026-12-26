/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { manualClock } from '../../../engine/ports.js';
import { clearScene, load1cbs, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { ElementLabel, ResidueLabel } from '../labels.js';
import { type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { hemeCif } from '../../../testing-cifs.js';
import { Focus } from '../../focus/index.js';
import { Selection } from '../../selection/index.js';
import { Hover } from '../index.js';

// EC-327: a hover label over a residue whose author and label numbering differ (the heme's methionine: label 1, author
// 23; chain label B, author A) shows the person's numbering (`config.targets.numbering`) and the other beside it, named
// (plugin › Interaction › Labels).

async function labelsFor(numbering: 'auth' | 'label', target: string) {
  const p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Hover],
    config: { targets: { numbering } },
    // the label budget (2 ms) is timed on the clock port: its frame time, so a loaded machine drops no line
    clock: manualClock({ now: 'frame' }),
  });
  await load1cbs(p.engine, 'heme', hemeCif());
  await p.settle();
  await p.run('hover.set', { target });
  const lines = p.models.hover.current.value!.lines.map((l) => l.text);
  await p.dispose();
  return lines;
}

describe('EC-327: the hover label with differing numbering', () => {
  it('author numbering (the default): the author’s first, the label’s beside it', async () => {
    const lines = await labelsFor('auth', 'A:23');
    expect(lines[0]).toBe('<b>MET 23</b> <small>author · 1 sequence</small>');
    expect(lines[1]).toMatch(/^Chain <b>A<\/b>/);
  });

  it('a slow machine drops no line: the labels are timed on the clock port, never the real clock', async () => {
    let t = 0;
    const real = vi.spyOn(performance, 'now').mockImplementation(() => (t += 5));
    try {
      const lines = await labelsFor('auth', 'A:23');
      expect(lines[0]).toBe('<b>MET 23</b> <small>author · 1 sequence</small>');
    } finally {
      real.mockRestore();
    }
  });

  it('label numbering: the label’s first, the author’s beside it', async () => {
    const lines = await labelsFor('label', 'label:A:1');
    expect(lines[0]).toBe('<b>MET 1</b> <small>sequence · 23 author</small>');
    expect(lines[1]).toMatch(/^Chain <b>A<\/b>/);
  });

  it('a chain whose names differ says both', async () => {
    const lines = await labelsFor('auth', 'A:508');
    expect(lines.find((l) => l.startsWith('Chain'))).toMatch(/^Chain <b>A<\/b> <small>· B in the file<\/small>/);
    const label = await labelsFor('label', 'label:B');
    expect(label.find((l) => l.startsWith('Chain'))).toMatch(/^Chain <b>B<\/b> <small>· A by the author<\/small>/);
  });
});

// The label lines over a structure whose numbering is not 1CBS's (plugin › Interaction › Labels): the person's numbering
// with the other beside it, an alternate location named.
let p: PointerTestPlugin;
beforeAll(async () => {
  p = await pointerTestPlugin();
  await clearScene(p.engine);
});
afterAll(() => p.dispose());

/** Residue 1 of chain A is 101 in the author's numbering; its CA has two locations (A, B), a second residue has none. */
const cif = [
  'data_NUMBERING',
  '_entry.id NUMBERING',
  'loop_',
  '_entity.id',
  '_entity.type',
  '_entity.pdbx_description',
  "1 polymer 'a peptide'",
  'loop_',
  '_atom_site.group_PDB',
  '_atom_site.id',
  '_atom_site.type_symbol',
  '_atom_site.label_atom_id',
  '_atom_site.label_alt_id',
  '_atom_site.label_comp_id',
  '_atom_site.label_asym_id',
  '_atom_site.label_entity_id',
  '_atom_site.label_seq_id',
  '_atom_site.pdbx_PDB_ins_code',
  '_atom_site.Cartn_x',
  '_atom_site.Cartn_y',
  '_atom_site.Cartn_z',
  '_atom_site.occupancy',
  '_atom_site.auth_asym_id',
  '_atom_site.auth_seq_id',
  '_atom_site.pdbx_PDB_model_num',
  'ATOM 1 C CA A ALA A 1 1 ? 0.0 0.0 0.0 0.6 A 101 1',
  'ATOM 2 C CA B ALA A 1 1 ? 0.2 0.0 0.0 0.4 A 101 1',
  'ATOM 3 C CA . GLY A 1 2 ? 3.8 0.0 0.0 1.0 A 102 1',
  '',
].join('\n');

const load = async () => {
  const loaded = await load1cbs(p.engine, 'numbering', cif);
  await p.settle();
  return p.engine.state.data.cells.get(loaded.structure)!.obj!.data as Structure;
};
const atom = (structure: Structure, index: number) =>
  StructureElement.Loci(structure, [{ unit: structure.units[0], indices: OrderedSet.ofSingleton(index as UnitIndex) }]);
const target = (atoms: number, residues: number) =>
  ({
    target: { select: { all: true } },
    key: '',
    byStructure: new Map(),
    count: { atoms, residues, chains: 1 },
    rule: 'named',
  }) as never;

describe('label lines over a structure with another numbering (atoms)', () => {
  it('the residue in the person’s numbering with the other beside it; the label one first when asked (EC-327)', async () => {
    const structure = await load();
    const loci = atom(structure, 0);
    const ctx = (numbering: 'auth' | 'label') => ({ numbering, surface: 'canvas', loci: () => loci }) as const;
    expect(ResidueLabel.line(target(1, 1), ctx('auth'))?.text).toBe(
      '<b>ALA 101</b> <small>author · 1 sequence</small>',
    );
    expect(ResidueLabel.line(target(1, 1), ctx('label'))?.text).toBe(
      '<b>ALA 1</b> <small>sequence · 101 author</small>',
    );
  });

  it('an alternate location is named by the atom’s line (EC-347)', async () => {
    const structure = await load();
    const ctx = (loci: StructureElement.Loci) => ({ numbering: 'auth', surface: 'canvas', loci: () => loci }) as const;
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 0)))?.text).toBe(
      '<b>CA</b> <small>alt A</small> <small>C</small>',
    );
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 1)))?.text).toBe(
      '<b>CA</b> <small>alt B</small> <small>C</small>',
    );
    // an atom with no location says none
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 2)))?.text).toBe('<b>CA</b> <small>C</small>');
  });
});
