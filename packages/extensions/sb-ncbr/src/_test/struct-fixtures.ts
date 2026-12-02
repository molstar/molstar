/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* fixtures: a small mmCIF with partial charges in the file's shape (7QPD's from the SB NCBR
// pipeline: two residues, two charge sets), and ChannelsDB's answer in the service's shape.

/** Two residues (ALA 1: 3 atoms, GLY 2: 2 atoms) with two charge sets. */
export function chargesCif(): string {
  const atoms = [
    ['1', 'N', 'N', 'ALA', '1', '0.0', '0.0', '0.0'],
    ['2', 'C', 'CA', 'ALA', '1', '1.5', '0.0', '0.0'],
    ['3', 'C', 'C', 'ALA', '1', '2.0', '1.4', '0.0'],
    ['4', 'N', 'N', 'GLY', '2', '3.3', '1.6', '0.0'],
    ['5', 'C', 'CA', 'GLY', '2', '3.9', '2.9', '0.0'],
  ];
  const charges = [
    [1, [-0.4, 0.1, 0.5, -0.3, 0.05]],
    [2, [-0.2, 0.2, 0.3, -0.1, 0.0]],
  ] as const;
  return [
    'data_CHRG',
    '_entry.id CHRG',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
    ...atoms.map(
      ([id, el, name, comp, seq, x, y, z]) => `ATOM ${id} ${el} ${name} ${comp} A 1 ${seq} ${x} ${y} ${z} A ${seq} 1`,
    ),
    'loop_',
    '_sb_ncbr_partial_atomic_charges_meta.id',
    '_sb_ncbr_partial_atomic_charges_meta.type',
    '_sb_ncbr_partial_atomic_charges_meta.method',
    "1 'empirical' 'SQE+qp/Schindler 2021 (CCD_gen)'",
    "2 'empirical' 'EEM/Racek 2016 (ccd2016_npa)'",
    'loop_',
    '_sb_ncbr_partial_atomic_charges.type_id',
    '_sb_ncbr_partial_atomic_charges.atom_id',
    '_sb_ncbr_partial_atomic_charges.charge',
    ...charges.flatMap(([type, values]) => values.map((c, i) => `${type} ${i + 1} ${c}`)),
    '',
  ].join('\n');
}

/** A tunnel's profile: `n` spheres along x from `x0`, radius 1.5 (ChannelsDB's `Profile` rows). */
function profile(x0: number, n = 6) {
  return Array.from({ length: n }, (_, i) => ({
    Radius: 1.5,
    FreeRadius: 1.5,
    T: i / (n - 1),
    Distance: i,
    X: x0 + i,
    Y: 0,
    Z: 0,
    Charge: 0,
  }));
}

/** ChannelsDB's answer (`/channels/pdb/<id>`): two reviewed tunnels and one transmembrane pore. */
export function channelsDbAnswer(): string {
  const tunnel = (id: string, type: string, x0: number) => ({
    Type: type,
    Id: id,
    Cavity: '1',
    Auto: true,
    Properties: {},
    Profile: profile(x0),
    Layers: {},
  });
  return JSON.stringify({
    Channels: {
      ReviewedChannels_MOLE: [tunnel('1', 'Tunnel', 0), tunnel('2', 'Tunnel', 10)],
      TransmembranePores_MOLE: [tunnel('3', 'Pore', 20)],
      CSATunnels_MOLE: [],
    },
  });
}

/** ChannelsDB's answer for an entry without tunnels. */
export const noTunnels = () => JSON.stringify({ Channels: { ReviewedChannels_MOLE: [], CSATunnels_MOLE: [] } });
