/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The MolViewSpec runtime's engine part (plugin › Engine › Lazy parts): its registry (the representations and themes
// a document names by: the surfaces, putty, backbone, the `physical` size theme) and its engine behavior. A
// default-composition module (`scripts/workspace/catalogs.json`): the one place the plugin composes the runtime's
// catalog, loaded with `load.ts`'s chunk.

import { MolViewSpec } from '@molstar/mvs/behavior';
import { MVSRuntimeRegistry } from '@molstar/mvs/registry';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginSpec } from '@molstar/plugin/spec';

/** The part for `engine`: a host's own composition may list the behavior already, then it is that one. */
export function mvsRuntimePart(engine: PluginContext) {
  return {
    registry: [MVSRuntimeRegistry],
    behaviors: engine.state.hasBehavior(MolViewSpec) ? [] : [PluginSpec.Behavior(MolViewSpec, { autoAttach: false })],
  };
}
