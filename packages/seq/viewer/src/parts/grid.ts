/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { GridType } from '@molstar/seq-core/render/grid';
import { GridLayout } from '@molstar/seq-core/render/layout/grid';
import { MatrixType } from '@molstar/seq-core/render/matrix';
import { registerMembers } from '@molstar/seq-core/render/members-hooks';
import { builtInPart } from './part.js';

// a grid's categorical axes (as `built-ins.ts` registers them)
registerMembers();

/** Two sequences against each other: contact maps, matrices, predicted errors. */
export const GridPart = /* @__PURE__ */ builtInPart('grid', [
  { kind: 'layout', layout: GridLayout },
  { kind: 'layer-type', type: GridType },
  { kind: 'layer-type', type: MatrixType },
]);
