/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// G3D's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares the
// `.g3d` format (listed lazy: a file of it loads the part, EC-54) and the hover line of a genomic position; the engine
// part (the reader, v5's visuals, the query symbols, v5's "Load Genome 3D (G3D)" action) is a chunk loaded at the
// first use.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { G3dFormatInfo, G3dId, G3dLabelId, G3dSessionKinds } from './struct/types.js';

export { G3dFormatInfo, G3dId, G3dLabelId, G3dSessionKinds } from './struct/types.js';

/** G3D (genome models), lazy: compose it in `extensions` (no viewer part: Home's Open files reads its format). */
export const G3d: LazyStructExtension = {
  id: G3dId,
  title: 'G3D (genome models)',
  stub: {
    formats: [G3dFormatInfo],
    session: { kinds: G3dSessionKinds },
    labels: [{ id: G3dLabelId, priority: 5 }],
  },
  load: () => import('./struct/plugin.js').then((m) => m.G3dLoaded),
};
