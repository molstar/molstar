/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/loci` (plugin › Targets, Names): a resolved target as the engine's loci, for a host that
// speaks `@molstar/model`. The one entry whose types name `Loci`: the root's never do (plugin › The plugin).

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Ref } from './models/scene-types.js';
import type { StructPlugin } from './plugin.js';
import type { ResolvedTarget } from './selection/types.js';

/** Each structure's atoms of `resolved` as a loci, by structure; a structure gone since the resolve is left out. */
export function toLoci(
  plugin: Pick<StructPlugin, 'models'>,
  resolved: ResolvedTarget,
): ReadonlyMap<Ref, StructureElement.Loci> {
  const out = new Map<Ref, StructureElement.Loci>();
  for (const [ref, { bundle }] of resolved.byStructure) {
    const structure = plugin.models.scene.structureData(ref);
    if (structure) out.set(ref, StructureElement.Bundle.toLoci(bundle, structure));
  }
  return out;
}
