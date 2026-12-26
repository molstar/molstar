/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Scene other row): lazy, its row
// "Membrane" declared by a stub whose `when` reads the plugin's facts only (a protein chain of 15 residues or more);
// the row itself (line, eye, body) is a chunk loaded with the plugin part, its `when` the same.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { LazyStructViewerExtension, SceneOtherRowOn, SceneOtherRowStub } from '@molstar/struct-viewer';
import { AnvilCommandIds, AnvilId, MembraneRowId, MinProteinLength } from './struct/types.js';

export { MembraneRowId };

const Coarse = new WeakMap<object, Map<string, ReadonlyState<boolean>>>();

/**
 * The stub's `when`, from the facts (no extension code): a protein chain of 15 residues or more, what ANVIL places a
 * membrane around (v5's `isApplicable`); a coarse model is the loaded row's `unavailable`. One state a plugin and
 * structure, so a view asking again follows the same state.
 */
export function proteinWhen(on: SceneOtherRowOn): ReadonlyState<boolean> {
  let byRef = Coarse.get(on.plugin);
  if (!byRef) Coarse.set(on.plugin, (byRef = new Map()));
  let s = byRef.get(on.structure);
  if (!s) {
    s = derive(
      on.plugin.models.scene.facts(on.structure),
      (f) => f !== 'pending' && (f.polymerLengths?.protein ?? 0) >= MinProteinLength,
    );
    byRef.set(on.structure, s);
  }
  return s;
}

/** What the stub and the loaded row share: one press of its eye computes the membrane, then shows it. */
export const MembraneRowDecl = {
  place: 'scene-other-row',
  id: MembraneRowId,
  label: 'Membrane',
  icon: 'layers',
  when: proteinWhen,
  about: 'Computed here with ANVIL',
  eye: { command: AnvilCommandIds.show, working: 'Computing…', first: { command: AnvilCommandIds.compute } },
} as const satisfies SceneOtherRowStub;

/** ANVIL's viewer part, lazy: compose it in the viewer spec's `extensions` (its plugin part is `Anvil`). */
export const AnvilViews: LazyStructViewerExtension = {
  id: AnvilId,
  stub: { places: [MembraneRowDecl] },
  load: () => import('./struct/viewer.js').then((m) => m.AnvilViewsLoaded),
};
