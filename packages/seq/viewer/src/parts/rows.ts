/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { LogoType } from '@molstar/seq-core/render/logo';
import { RowsType } from '@molstar/seq-core/render/rows';
import { builtInPart } from './part.js';

/** Many sequences under each other: an alignment's rows and its logo. */
export const RowsPart = /* @__PURE__ */ builtInPart('rows', [
  { kind: 'layer-type', type: RowsType },
  { kind: 'layer-type', type: LogoType },
]);
