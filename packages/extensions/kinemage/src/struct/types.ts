/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* shapes (the package's `_spec`): ids the stub and the loaded part share; no engine code.

import type { StructFormat } from '@molstar/struct-plugin/load/types';

export const KinemageId = 'kinemage';

/**
 * The format as Struct* lists it: the engine reader's id, name and extension (v5's `KINFormatProvider`), read by the
 * reader's own visuals (`other`: the kinemages' shapes, not the structure presets). Text, never sniffed: by its name.
 */
export const KinFormatInfo: StructFormat = {
  id: 'KIN',
  label: 'Kinemage',
  category: 'other',
  extensions: ['kin'],
  binary: false,
};

/**
 * The kinemage's transformers as session kinds (plugin › Session › Data: `ns.x` is `ns:x`): a session holding one
 * loads the extension first.
 */
export const KinemageSessionKinds = [
  'sb-kinemage:sb-kinemage-parse',
  'sb-kinemage:sb-kinemage-select',
  'sb-kinemage:sb-kinemage-visibility-controller',
  'sb-kinemage:sb-kinemage-shape-points-provider',
  'sb-kinemage:sb-kinemage-shape-lines-provider',
  'sb-kinemage:sb-kinemage-shape-mesh-provider',
  'sb-kinemage:sb-kinemage-shape-spheres-provider',
];
