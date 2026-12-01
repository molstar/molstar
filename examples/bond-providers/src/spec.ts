/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import type { StructPluginSpec } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { DefaultStructViewerSpec, type StructViewerSpec } from '@molstar/struct-viewer';
import { BondProviders } from './extension.js';

/**
 * The default Struct* plugin with the example's extension (`BondProviders`: its providers, the bond-orders extension's
 * perception, the ball-and-stick preset and the loads) beside the default registry's bonds (`DefaultBonds`: 'none' and
 * 'per-unit'). The Scene's inspector shows a structure's Bonds field.
 */
export function BondProvidersPluginSpec(): StructPluginSpec {
  const spec = DefaultStructPluginSpec();
  return { ...spec, extensions: [...(spec.extensions ?? []), BondProviders] };
}

/** The default Struct* viewer. */
export function BondProvidersViewerSpec(): StructViewerSpec {
  return DefaultStructViewerSpec();
}
