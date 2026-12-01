/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import type { StructPluginSpec } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { DefaultStructViewerSpec, type StructViewerSpec } from '@molstar/struct-viewer';
import { bondProviders, type CameraLink } from './extension.js';

/**
 * The default Struct* plugin with the example's extension (`bondProviders`, its cameras in `cameras`: its providers, the bond-orders extension's
 * perception, the ball-and-stick preset and the loads) beside the default registry's bonds (`DefaultBonds`: 'none' and
 * 'per-unit').
 */
export function BondProvidersPluginSpec(cameras?: CameraLink): StructPluginSpec {
  const spec = DefaultStructPluginSpec();
  return { ...spec, extensions: [...(spec.extensions ?? []), bondProviders(cameras)] };
}

/** The default Struct* viewer. */
export function BondProvidersViewerSpec(): StructViewerSpec {
  return DefaultStructViewerSpec();
}
