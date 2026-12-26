/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';

type Tool = StructPlugin['models']['tool'];
const NoTool = new State<Tool['value']>(undefined).asReadonly;

/** The tool on (plugin › Tools › Tool mode); none, ever, in a plugin composed without `Tools`. */
export const toolOf = (plugin: StructPlugin): ReadonlyState<Tool['value']> =>
  (plugin.models as { readonly tool?: Tool }).tool ?? NoTool;
