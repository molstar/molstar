/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { type Connection, Wwpdb, WwpdbCommandIds } from '../struct-plugin.js';

// wwPDB's Struct* part (the package's `_spec`): v5's chemical component preset over a CCD file (its ideal and model
// coordinates, its bonds and charges from the dictionary), and v5's struct_conn functions as commands on a structure.

/** A chemical component (the CCD's layout): an acetate ion, its charge on O2, a double bond, ideal and model atoms. */
const AcetateCcd = `data_ACT
_chem_comp.id ACT
_chem_comp.name 'ACETATE ION'
_chem_comp.type NON-POLYMER
_chem_comp.pdbx_formal_charge -1
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
_chem_comp_atom.pdbx_ordinal
ACT C  C 0  N 10.0 10.0 10.0 0.0 0.0 0.0 1
ACT O1 O 0  N 11.2 10.0 10.0 1.2 0.0 0.0 2
ACT O2 O -1 N 9.4 11.0 10.0 -0.6 1.0 0.0 3
ACT CH3 C 0 N 9.3 8.7 10.0 -0.7 -1.3 0.0 4
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
_chem_comp_bond.pdbx_ordinal
ACT C O1 DOUB N 1
ACT C O2 SING N 2
ACT C CH3 SING N 3
`;

/** 1TQN's few atoms with a struct_conn: the heme's iron bound to the methionine's sulfur. */
const connCif = () => `${hemeCif().replace(/HEME/g, '1TQN')}loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.pdbx_ptnr1_label_alt_id
_struct_conn.pdbx_ptnr1_PDB_ins_code
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_ptnr2_label_alt_id
_struct_conn.pdbx_ptnr2_PDB_ins_code
_struct_conn.ptnr2_auth_seq_id
_struct_conn.pdbx_dist_value
metalc1 metalc A MET 1 SD ? ? 23 B HEM . FE ? ? 508 2.30
`;

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'wwpdb')?.state;
type Outcome = { ok: boolean; message?: string; value?: unknown };
const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<Outcome>;

async function setup(data: string, options: object = {}) {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, extensions: [Wwpdb] });
  const r = await plugin.api.data.loadData({ data, format: 'mmcif', ...options }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structures = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
  return { p: plugin, structures };
}

const nodes = (p: StructPlugin, ref: string) => [
  ...p.models.scene.children(ref).value,
  ...p.models.scene.children(ref, 'components').value,
];

describe('wwPDB: chemical components (Struct*)', () => {
  it('a CCD file: its ideal and model coordinates two models, its bonds and charges the dictionary’s', async () => {
    const { p, structures } = await setup(AcetateCcd, { models: 'structures' });
    expect(structures).toHaveLength(2);
    const [ideal, model] = structures.map((s) => p.models.scene.structureData(s)!);
    const x = (s: typeof ideal) => s.model.atomicConformation.x[0];
    expect([x(ideal), x(model)]).toEqual([0, 10]);
    // the bonds: three (each listed both ways), the double one of order 2; the charge on O2
    const unit = ideal.units[0] as any;
    expect(unit.bonds.edgeCount).toBe(3);
    expect(Array.from(unit.bonds.edgeProps.order as ArrayLike<number>).sort()).toEqual([1, 1, 1, 1, 2, 2]);
    const charges = ideal.model.atomicHierarchy.atoms.pdbx_formal_charge;
    expect([0, 1, 2, 3].map((i) => charges.value(i))).toEqual([0, 0, -1, 0]);
  });

  it('v5’s Chemical Component preset: in the catalog before the part loads; applied, a named component in ball and stick', async () => {
    const { p, structures } = await setup(AcetateCcd);
    expect(state(p)).toBe('stub');
    const preset = p.models.presets.get('preset-structure-representation-chemical-component');
    expect(preset).toMatchObject({ id: 'ext:wwpdb-chemical-component', title: 'Chemical Component' });
    const r = await run(p, 'structure.apply-preset', {
      preset: 'ext:wwpdb-chemical-component',
      params: { coordinateType: 'model', aromaticBonds: false },
    });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const component = nodes(p, structures[0]).find((n) => n.kind === 'component');
    expect(component?.label).toBe('Model');
    expect(state(p)).toBe('stub');
  });
});

describe('wwPDB: connections (Struct*)', () => {
  it('lists the file’s struct_conn as v5’s records (a read)', async () => {
    const { p, structures } = await setup(connCif());
    const r = await run(p, WwpdbCommandIds.connections, { structure: structures[0] });
    expect(r.ok, r.message).toBe(true);
    expect(state(p)).toBe('loaded');
    const [c] = r.value as Connection[];
    expect(c).toMatchObject({
      id: 'metalc1',
      distance: 2.3,
      partner1: { asymId: 'A', compId: 'MET', atomId: 'SD', authSeqId: 23 },
      partner2: { asymId: 'B', compId: 'HEM', atomId: 'FE', seqId: undefined, authSeqId: 508 },
    });
  });

  it('inspects one (its residues and atoms, one step) and clears it (one step)', async () => {
    const { p, structures } = await setup(connCif());
    const steps = p.models.history.steps.value.length;
    const r = await run(p, WwpdbCommandIds.inspectConnection, { structure: structures[0], id: 'metalc1' });
    expect(r.ok, r.message).toBe(true);
    expect(r.value).toBe(2);
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(nodes(p, structures[0]).map((n) => n.label)).toEqual(
      expect.arrayContaining(['metalc1 (residues)', 'metalc1 (atoms)']),
    );
    const c = await run(p, WwpdbCommandIds.clearConnections, { structure: structures[0] });
    expect(c.ok, c.message).toBe(true);
    await p.settle();
    expect(nodes(p, structures[0]).map((n) => n.label)).not.toContain('metalc1 (atoms)');
    const missing = await run(p, WwpdbCommandIds.inspectConnection, { structure: structures[0], id: 'nope' });
    expect(missing.ok).toBe(false);
    expect(missing.message).toMatch(/no connection "nope"/);
  });
});
