/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Scene other row): lazy,
// its row declared by a stub whose `when` reads the plugin's facts only (an assembly of two polymer chains or more);
// the row itself (line, eye, body) is a chunk loaded with the plugin part, its `when` the same (what is cheaply known is
// never offered), what only running tells (the service's answer) its `unavailable` (ui tree spec §4).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { SceneFacts } from '@molstar/struct-plugin/extension';
import type { LazyStructViewerExtension, SceneOtherRowOn, SceneOtherRowStub } from '@molstar/struct-viewer';
import {
  AssemblySymmetryCommandIds,
  AssemblySymmetryId,
  type AssemblySymmetryModel,
  type SymmetryRow,
  SymmetryRowId,
} from './struct/types.js';

export { SymmetryRowId };

/** Polymer chain instances (by operator) in a structure's facts: a single one has no symmetry but C1. */
export function polymerInstances(f: SceneFacts): number {
  const polymers = new Set(f.entities.filter((e) => e.kind === 'polymer').map((e) => e.id));
  return f.chains.filter((c) => polymers.has(c.entity)).length;
}

const Coarse = new WeakMap<object, Map<string, ReadonlyState<boolean>>>();

/**
 * The stub's `when`, coarse (no extension code): a PDB entry (the service annotates no other source: a Model Archive
 * entry has no RCSB symmetry) that lists assemblies or is integrative (v5's `isApplicable`), of two polymer chain
 * instances or more. One state a plugin and structure, so a view
 * asking again follows the same state.
 */
export function coarseWhen(on: SceneOtherRowOn): ReadonlyState<boolean> {
  let byRef = Coarse.get(on.plugin);
  if (!byRef) Coarse.set(on.plugin, (byRef = new Map()));
  let s = byRef.get(on.structure);
  if (!s) {
    s = derive(
      on.plugin.models.scene.facts(on.structure),
      (f) => f !== 'pending' && !!f.pdbEntry && !!f.assemblies && polymerInstances(f) >= 2,
    );
    byRef.set(on.structure, s);
  }
  return s;
}

/** The structure's row as the plugin part has it; none before that is loaded. */
export const symmetryRow = (on: SceneOtherRowOn): ReadonlyState<SymmetryRow> | undefined =>
  (on.plugin.models.ext[AssemblySymmetryId] as { symmetry?: AssemblySymmetryModel } | undefined)?.symmetry?.row(
    on.structure,
  );

/** Whether the service lists a symmetry with axes (past C1). */
export const hasAxes = (r: SymmetryRow | undefined): boolean => !!r?.symmetries?.some((s) => s.symbol !== 'C1');

/**
 * What the stub and the loaded row share: one press of its eye fetches the symmetries, then shows the axes. The service
 * is the engine's config, named once the plugin part is in.
 */
export const SymmetryRowDecl = {
  place: 'scene-other-row',
  id: SymmetryRowId,
  label: 'Assembly symmetry',
  icon: 'axis-3d',
  when: coarseWhen,
  about: (on: SceneOtherRowOn) => {
    const service = symmetryRow(on)?.value.service;
    return service ? `From ${service}` : 'Fetched when shown';
  },
  eye: {
    command: AssemblySymmetryCommandIds.show,
    working: (on: SceneOtherRowOn) => {
      const service = symmetryRow(on)?.value.service;
      return service ? `Fetching from ${service}…` : 'Fetching…';
    },
    first: {
      command: AssemblySymmetryCommandIds.fetch,
      ready: (on: SceneOtherRowOn) => hasAxes(symmetryRow(on)?.value),
    },
  },
} as const satisfies SceneOtherRowStub;

/** Assembly symmetry's viewer part, lazy: compose it in the viewer spec's `extensions`. */
export const AssemblySymmetryViews: LazyStructViewerExtension = {
  id: AssemblySymmetryId,
  stub: { places: [SymmetryRowDecl] },
  load: () => import('./struct/viewer.js').then((m) => m.AssemblySymmetryViewsLoaded),
};
