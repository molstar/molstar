/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// G3D's Struct* shapes (the package's `_spec`): ids the stub and the loaded part share; no engine code.

import type { StructFormat } from '@molstar/struct-plugin';

export const G3dId = 'g3d';
export const G3dLabelId = 'g3d.position';

/** The kinds of its cells in a session: the stub declares them, so a session holding one loads the part first. */
export const G3dSessionKinds = ['g3d-header-from-file', 'g3d-header-from-url', 'g3d-trajecotry'];

/**
 * The format as Struct* lists it: the engine reader's id, name and extension (v5's `G3dProvider`), read by the reader's
 * own visuals (`other`: v5's load, a component per haplotype), not the structure presets.
 */
export const G3dFormatInfo: StructFormat = {
  id: 'g3d',
  label: 'G3D',
  category: 'other',
  extensions: ['g3d'],
  binary: true,
};
