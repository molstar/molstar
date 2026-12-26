/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import { QueryLanguages } from '../languages.js';
import { errorOffset } from '../languages.js';
import { parseAddress } from '../address.js';
import type { StructTargetReader } from '../reader.js';
import type { Target } from '../types.js';

// The target reader (plugin › Targets): every text form, the normal form, printing back, resolution per structure.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
let targets: StructTargetReader;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection] });
  one = await load1cbs(p.engine);
  await p.settle();
  targets = (p.plugin as unknown as { targets: StructTargetReader }).targets;
});
afterAll(() => p.dispose());

const atoms = (t: string | Target) => p.plugin.targets.resolve(t).count.atoms;

describe('reading text into targets', () => {
  it('reads every text form into one serializable Target (F-SEL-7, F-SEL-8, F-SEL-13)', () => {
    expect(targets.read('selection')).toEqual({ select: { selection: true } });
    expect(targets.read('focus')).toEqual({ select: { live: 'focus' } });
    expect(targets.read('all')).toEqual({ select: { all: true } });
    expect(targets.read('Ligands')).toEqual({ select: { keyword: 'ligand' } });
    expect(targets.read('ions')).toEqual({ select: { keyword: 'ion' } });
    expect(targets.read(`@${one.polymer}`)).toEqual({ select: { node: one.polymer } });
    expect(targets.read('A:12-40')).toEqual({ select: { address: 'A:12-40' } });
    expect(targets.read('A/120, B 1-3,')).toEqual({ select: { address: 'A/120, B 1-3,' } });
    expect(targets.read('resn REA')).toEqual({ select: { query: 'resn REA', language: 'pymol' } });
    expect(targets.read('(sel.atom.atom-groups :residue-test (= atom.label_comp_id REA))').select).toMatchObject({
      language: 'molscript',
    });
    expect(targets.read('resname REA', { language: 'vmd' }).select).toMatchObject({ language: 'vmd' });
    // plain JSON: what a session stores
    const t = targets.read('A:12-40.CA');
    expect(JSON.parse(JSON.stringify(t))).toEqual(t);
  });

  it('EC-5: a broken query is explained with its position and never run', () => {
    let error: { code?: string; data?: { offset?: number } } | undefined;
    try {
      targets.read('resn REA and (');
    } catch (e) {
      error = e as typeof error;
    }
    expect(error?.code).toBe('struct.target.invalid-query');
    expect(error?.data?.offset).toBe(9);
    expect(errorOffset('a\nbc d', 'expected EOF at line 2 column 3')).toBe(4);
    expect(() => targets.read('resn REA', { language: 'cobol' })).toThrow(
      expect.objectContaining({ code: 'struct.target.unknown-language' }),
    );
  });

  it('EC-5: a command refuses a broken query on its target field, before it runs', async () => {
    const r = await p.plugin.commands.run('selection.set', { target: 'resn REA and (' });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'target' });
    expect(!r.ok && r.detail?.code).toBe('struct.target.invalid-query');
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
  });

  it('a minimal plugin reads MolScript only: other query text is MolScript, PyMOL not composed', async () => {
    const minimal = await sceneTestPlugin();
    try {
      expect(minimal.plugin.targets.languages.map((l) => l.id)).toEqual(['molscript']);
      expect(() => minimal.plugin.targets.read('resn REA', { language: 'pymol' })).toThrow(
        expect.objectContaining({ code: 'struct.target.unknown-language' }),
      );
    } finally {
      await minimal.dispose();
    }
  });
});

describe('words a query language owns are never chains', () => {
  it('PyMOL and VMD words before a number read as queries; HOH, REA, CA, 1CBS are never chains', () => {
    const neverAddress = (text: string, language?: string) => {
      expect(parseAddress(text)).toBeUndefined();
      try {
        const t = targets.read(text, language ? { language } : undefined);
        // a residue's name the structure has is that, never a chain
        if ('address' in t.select) expect(['HOH', 'REA', 'CA']).toContain(text);
      } catch (e) {
        expect((e as { code?: string }).code).toBe('struct.target.invalid-query');
      }
    };
    for (const t of ['resi 12', 'resi 12-40', 'id 5', 'index 10', 'b 50', 'q 1', 'HOH', 'REA', 'CA', '1CBS']) {
      neverAddress(t);
    }
    neverAddress('resid 12', 'vmd');
    expect(targets.read('resi 12').select).toEqual({ query: 'resi 12', language: 'pymol' });
    expect(targets.read('resid 12', { language: 'vmd' }).select).toMatchObject({ language: 'vmd' });
    expect(atoms('resi 12-40')).toBe(atoms('A:12-40'));
    // capitals and a separator are an address
    expect(targets.read('B 50').select).toEqual({ address: 'B 50' });
    expect(targets.read('A').select).toEqual({ address: 'A' });
  });

  it('a named selection whose name is also a keyword or an address is ambiguous with both readings', async () => {
    await p.run('selection.set', { target: 'ligand' });
    await p.run('selection.save-named', { name: 'water' });
    try {
      expect(() => targets.read('water')).toThrow(
        expect.objectContaining({ code: 'struct.target.ambiguous', data: { readings: expect.any(Array) } }),
      );
    } finally {
      await p.run('selection.remove-named', { name: 'water' });
      await p.run('selection.clear');
    }
  });
});

describe('the normal form and printing back', () => {
  it('equal targets have one key; unions flattened and sorted', () => {
    const k = (t: Target) => targets.key(t);
    expect(k(targets.read('ligand'))).toBe(k({ select: { keyword: 'Ligand' } }));
    const a: Target = { select: { combine: 'union', of: [{ keyword: 'water' }, { keyword: 'ion' }] } };
    const b: Target = {
      select: { combine: 'union', of: [{ keyword: 'ion' }, { combine: 'union', of: [{ keyword: 'water' }] }] },
    };
    expect(k(a)).toBe(k(b));
    expect(k(a)).not.toBe(k({ select: { keyword: 'water' } }));
  });

  it('prints each text form back (round trip)', () => {
    for (const text of [
      'selection',
      'focus',
      'all',
      'ligand',
      `@${one.polymer}`,
      'A:12-40',
      'label:A:1-3',
      'resn REA',
    ]) {
      expect(targets.print(targets.read(text))).toBe(text);
    }
    expect(targets.print({ select: { expression: { head: { name: 'x' } } } })).toBeUndefined();
  });
});

describe('resolution', () => {
  it('resolves per current structure with counts; keywords, addresses, queries agree', () => {
    const r = p.plugin.targets.resolve('ligand');
    expect([...r.byStructure.keys()]).toEqual([one.structure]);
    expect(r.count).toEqual({ atoms: 22, residues: 1, chains: 1 });
    expect(r.rule).toBe('visible');
    expect(atoms('resn REA')).toBe(22);
    expect(atoms({ select: { query: 'resname REA', language: 'vmd' } })).toBe(22);
    expect(atoms('A:1-10')).toBeGreaterThan(0);
    expect(atoms('A:1-10.CA')).toBe(10);
    expect(atoms('label:A:1-10.CA')).toBe(10);
    expect(atoms('1')).toBeGreaterThan(atoms('A:1-10'));
    expect(atoms({ select: { around: { keyword: 'ligand' }, radius: 5 } })).toBeGreaterThan(22);
    expect(atoms(`@${one.polymer}`)).toBe(atoms('polymer'));
    expect(atoms('A:9999')).toBe(0);
  });

  it('caches by key and structure version: a repeated target costs a lookup', () => {
    const before = targets.cached;
    const a = targets.resolveLoci('water').loci.get(one.structure);
    const b = targets.resolveLoci({ select: { keyword: 'water' } }).loci.get(one.structure);
    expect(b).toBe(a);
    expect(targets.cached).toBeLessThanOrEqual(before + 1);
  });

  it('EC-270: a number two residues share selects both unless the insertion code is given', async () => {
    // three CA atoms, author numbers 12, 12A and 13
    const row = (id: number, comp: string, seq: number, ins: string, auth: number) =>
      `ATOM ${id} C CA . ${comp} A 1 ${seq} ${ins} ${id * 3.8} 0 0 1 0 ${auth} ${comp} A CA 1`;
    const cif = [
      'data_INS',
      'loop_',
      ...[
        'group_PDB',
        'id',
        'type_symbol',
        'label_atom_id',
        'label_alt_id',
        'label_comp_id',
        'label_asym_id',
        'label_entity_id',
        'label_seq_id',
        'pdbx_PDB_ins_code',
        'Cartn_x',
        'Cartn_y',
        'Cartn_z',
        'occupancy',
        'B_iso_or_equiv',
        'auth_seq_id',
        'auth_comp_id',
        'auth_asym_id',
        'auth_atom_id',
        'pdbx_PDB_model_num',
      ].map((c) => `_atom_site.${c}`),
      row(1, 'ALA', 1, '?', 12),
      row(2, 'GLY', 2, 'A', 12),
      row(3, 'SER', 3, '?', 13),
      '',
    ].join('\n');
    const data = await p.engine.builders.data.rawData({ data: cif, label: 'ins' });
    const trajectory = await p.engine.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await p.engine.builders.structure.createModel(trajectory);
    const structure = await p.engine.builders.structure.createStructure(model);
    await p.settle();
    try {
      const n = (address: string) => atoms({ structures: [structure.ref], select: { address } });
      expect(n('A:12')).toBe(2);
      expect(n('A:12A')).toBe(1);
      expect(n('A:12-13')).toBe(3);
      expect(n('A:12A-13')).toBe(2);
      expect(n('label:A:2')).toBe(1);
    } finally {
      await p.run('structure.remove', { structure: structure.ref });
    }
  });

  it('a bundle of another structure version selects nothing; exact atoms of this one resolve', () => {
    const r = p.plugin.targets.resolve('ligand');
    const { bundle } = r.byStructure.get(one.structure)!;
    expect(atoms({ select: { bundle, structureHash: 'other' } })).toBe(0);
    expect(atoms({ select: { bundle } })).toBe(22);
  });

  it('struct.target.ambiguous: a target meant for one structure in two names both on its field', async () => {
    const two = await load1cbs(p.engine, '1cbs-b');
    try {
      expect(() => targets.resolveLoci('ligand', { single: true })).toThrow(
        expect.objectContaining({
          code: 'struct.target.ambiguous',
          data: expect.objectContaining({ structures: [one.structure, two.structure] }),
        }),
      );
      // named structures are not ambiguous
      expect(() =>
        targets.resolveLoci({ structures: [two.structure], select: { keyword: 'ligand' } }, { single: true }),
      ).not.toThrow();
    } finally {
      await p.run('structure.remove', { structure: two.structure });
    }
  });
});
