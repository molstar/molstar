/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { getFileNameInfo } from '@molstar/core/util/file-info';
import { DefaultFormats } from '@molstar/plugin/default-registry';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import { DataFormatRegistry } from '@molstar/plugin/state/formats/registry';
import type { DataFormatProvider } from '@molstar/plugin/state/formats/provider';
import { formatsOf } from '../../features/data-loads/index.js';
import type { LoadResult } from '../types.js';
import type { StructPlugin } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { recordingAssets, testStructPlugin } from '../../testing.js';

// Several readers of one extension chosen as v5 chooses (plugin › Loading › Formats): v5's default registry's `auto`
// (its auto order, each reader's `isApplicable` on the data) against the plugin's detection by name and first bytes.

/** A CIF core file (a small crystal: fractional coordinates), not an mmCIF. */
const CoreCif = `data_test
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0.10 0.10 0.10
O1 O 0.22 0.10 0.10
`;

const MmCif = `data_1abc
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 C CA ALA A 1 0.0 0.0 0.0
`;

/** A LAMMPS trajectory dump: one frame of two atoms. */
const Lammpstrj = `ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id type x y z
1 1 0.0 0.0 0.0
2 1 1.0 0.0 0.0
`;

/** v5's default registry (`DefaultFormats`), its `auto` choice for a file of `name` holding `text`. */
function v5Choice(name: string, text: string): string | undefined {
  const registry = new DataFormatRegistry();
  for (const p of DefaultFormats.formats ?? []) registry.add(p as DataFormatProvider);
  return registry.auto(getFileNameInfo(name), new SO.Data.String(text))?.name;
}

const port = recordingAssets((url) => (url.endsWith('crystal.cif') ? CoreCif : undefined));
let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: port,
    config: { security: { host: 'app' } },
  });
});
afterAll(async () => {
  await plugin?.dispose();
});

const ours = (name: string, text: string) =>
  formatsOf(plugin.config)!.detect({ name, head: new TextEncoder().encode(text) }).id;

describe("a name's readers chosen as v5's", () => {
  it('CIF core by its data, not its extension: a .cif of fractional coordinates is cifCore, an mmCIF mmcif', () => {
    expect(v5Choice('crystal.cif', CoreCif)).toBe('cifCore');
    expect(ours('crystal.cif', CoreCif)).toBe('cifCore');
    expect(v5Choice('1abc.cif', MmCif)).toBe('mmcif');
    expect(ours('1abc.cif', MmCif)).toBe('mmcif');
  });

  it(".lammpstrj: v5's first reader of it in its auto order (the coordinates)", () => {
    const v5 = v5Choice('md.lammpstrj', Lammpstrj);
    expect(v5).toBe('lammpstrj');
    expect(ours('md.lammpstrj', Lammpstrj)).toBe(v5);
  });

  it('a CIF core file by URL and by file loads as a structure', async () => {
    const byUrl = await plugin.api.data.loadUrl({ url: 'https://cod.example.org/crystal.cif' });
    expect(byUrl.ok, byUrl.ok ? '' : byUrl.message).toBe(true);
    expect((byUrl.value as LoadResult).structures).toHaveLength(1);
    const byFile = await plugin.api.data.loadFiles({
      files: [{ name: 'crystal.cif', bytes: new TextEncoder().encode(CoreCif) }],
    });
    expect(byFile.ok, byFile.ok ? '' : byFile.message).toBe(true);
  });
});
