/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* entries (the extension's `_spec`), over the real plugin with the part lazy as the app composes it: a
// chemical component (a CCD file made in code: acetate's ideal and model coordinates) loaded with v5's "Chemical
// Component" hierarchy, and a structure with a `struct_conn` (1TQN's few atoms: the heme's iron bound to the
// methionine) whose connection is inspected. The extension has no panel: its presets are the load's and the pickers',
// its commands the palette's.

import { hemeCif } from '@molstar/struct-plugin/testing-cifs';
import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/wwPDB', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.wwpdb;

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

const ccd = (params?: object) =>
  ({
    data: AcetateCcd,
    format: 'mmcif',
    extra: {
      models: 'structures',
      hierarchy: { id: 'ext:wwpdb-chemical-component-hierarchy', ...(params ? { params } : {}) },
    },
  }) as const;

/** A chemical component: its ideal and model coordinates two structures (the model's hidden), v5's hierarchy. */
export const ChemicalComponent = extensionStory({ entry, load: ccd(), steps: (c) => c.tick() }, [
  'check: acetate as ball and stick with its double bond, the "Ideal" structure shown and the "Model" one hidden (two structures in the Scene, their components named Ideal and Model).',
]);

/** The model superposed on the ideal: both shown. */
export const Superposed = extensionStory(
  { entry, load: ccd({ showOriginalCoordinates: false, shownCoordinateType: 'both' }), steps: (c) => c.tick() },
  [
    'check: one acetate drawing ("2 structures · 8 atoms", the pill "Loaded data (2)"): the model\'s atoms coincide with the ideal\'s, both shown.',
  ],
);

const inspect = async (c: ExtensionContext) => {
  await c.plugin.extensions.load('wwpdb');
  await c.viewer.run('wwpdb.inspect-connection', { structure: c.structure(), id: 'metalc1' });
  await c.tick();
};

/** A connection inspected: its two residues shown with their atoms, the camera on them. */
export const Connection = extensionStory({ entry, load: { data: connCif(), format: 'mmcif' }, steps: inspect }, [
  "check: the methionine and the heme's iron shown as ball and stick (the connection metalc1, 2.30 Å) and the camera on them; the ran strip lists wwpdb.inspect-connection.",
]);

/** Narrow: the sheet. */
export const Narrow = extensionStory({ entry, load: ccd(), width: '380px', height: '720px', steps: (c) => c.tick() }, [
  'check: at 380 px the canvas and the panel fit; nothing overflows.',
]);
