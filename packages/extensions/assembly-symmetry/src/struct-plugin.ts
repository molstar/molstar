/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares the commands (`assembly-symmetry.fetch`, `.show`, `.hide`, `.set`) and the axes' session kind; the engine
// part (the fetch, the property, the axes, the cluster theme, the model) is a chunk loaded at the first use.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { AssemblySymmetryCommandIds as Ids, AssemblySymmetryId, AssemblySymmetryParams } from './struct/types.js';

export {
  type AssemblySymmetryModel,
  AssemblySymmetryCommandIds,
  AssemblySymmetryId,
  AssemblySymmetryParams,
  type FetchArgs,
  type HideArgs,
  rowLine,
  type SetArgs,
  type ShowArgs,
  type SymmetryInfo,
  symmetryLabel,
  type SymmetryRow,
} from './struct/types.js';

/** The axes' transformer as a session kind (plugin › Session › Data): a session holding axes loads the extension. */
export const AxesSessionKind = 'ms-plugin:assembly-symmetry-3d';

const category = 'Assembly symmetry';

/** Assembly symmetry, lazy: compose it in `extensions` (its viewer part is `AssemblySymmetryViews`). */
export const AssemblySymmetry: LazyStructExtension = {
  id: AssemblySymmetryId,
  title: 'Assembly symmetry',
  stub: {
    commands: [
      {
        id: Ids.fetch,
        title: 'Fetch the assembly symmetry',
        category,
        params: AssemblySymmetryParams.fetch,
        effect: 'read',
      },
      {
        id: Ids.show,
        title: 'Show the symmetry axes',
        category,
        params: AssemblySymmetryParams.show,
        effect: 'commit',
      },
      {
        id: Ids.hide,
        title: 'Hide the symmetry axes',
        category,
        params: AssemblySymmetryParams.hide,
        effect: 'commit',
      },
      {
        id: Ids.set,
        title: 'Set the assembly symmetry',
        category,
        params: AssemblySymmetryParams.set,
        effect: 'commit',
      },
    ],
    session: { kinds: [AxesSessionKind] },
  },
  load: () => import('./struct/plugin.js').then((m) => m.AssemblySymmetryLoaded),
};
