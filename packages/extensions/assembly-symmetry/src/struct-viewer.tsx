/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Scene other row): lazy,
// its row declared by a stub whose `when` reads the plugin's facts only (an assembly of two polymer chains or more);
// the row itself (line, eye, body) is a chunk loaded with the plugin part, its `when` the model's (a PDB assembly).

import { derive } from '@molstar/core/reactive';
import type { SceneFacts } from '@molstar/struct-plugin/models/scene-types';
import type { LazyStructViewerExtension, SceneOtherRowOn } from '@molstar/struct-viewer';
import { AssemblySymmetryId, SymmetryRowId } from './struct/types.js';

export { SymmetryRowId };

/** Polymer chain instances (by operator) in a structure's facts: a single one has no symmetry but C1. */
export function polymerInstances(f: SceneFacts): number {
  const polymers = new Set(f.entities.filter((e) => e.kind === 'polymer').map((e) => e.id));
  return f.chains.filter((c) => polymers.has(c.entity)).length;
}

/** The stub's `when`, coarse (no extension code): a structure of two polymer chain instances or more. */
export const coarseWhen = (on: SceneOtherRowOn) =>
  derive(on.plugin.models.scene.facts(on.structure), (f) => f !== 'pending' && polymerInstances(f) >= 2);

/** Assembly symmetry's viewer part, lazy: compose it in the viewer spec's `extensions`. */
export const AssemblySymmetryViews: LazyStructViewerExtension = {
  id: AssemblySymmetryId,
  stub: {
    places: [
      { place: 'scene-other-row', id: SymmetryRowId, label: 'Assembly symmetry', icon: 'axis-3d', when: coarseWhen },
    ],
  },
  load: () => import('./struct/viewer.js').then((m) => m.AssemblySymmetryViewsLoaded),
};
