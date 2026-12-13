/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Unit cell row (viewer › Scene › Extras): a structure with a crystal cell gets a row in Extras, off until its
// eye is pressed (`structure.show-unit-cell`); a structure without a cell has none. One cell a model. A Scene other row part like an
// extension's. Its inspector body is v5's properties of the cell (`scene-unit-cell-view.tsx`, a chunk).

import { derive } from '@molstar/core/reactive';
import { lazyView } from '@molstar/ui/shell/view-frame';
import type { SceneNode } from '@molstar/struct-plugin';
import type { SceneOtherRowOn, SceneOtherRowPart } from '../../spec.js';

export const UnitCellRowId = 'core.other.unit-cell';

const facts = (on: SceneOtherRowOn) => on.plugin.models.scene.facts(on.structure);

/**
 * Whether the structure's cell is drawn and `test` holds of it: one cell per model, tagged or not (a preset's, a
 * session's), the shape that owns the structure's model.
 */
const cellOf = (on: SceneOtherRowOn, test: (n: SceneNode) => boolean) =>
  derive([on.plugin.models.scene.roots, on.plugin.models.scene.node(on.structure)], (roots, s) =>
    roots.some((n) => n.owned && s?.model !== undefined && n.model === s.model && test(n)),
  );

/** The Unit cell row: shown while the structure has a crystal cell; its eye shows the cell the command makes. */
export const UnitCellRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: UnitCellRowId,
  label: 'Unit cell',
  icon: 'box',
  when: (on) => derive(facts(on), (f) => f !== 'pending' && f.spaceGroup !== undefined),
  line: (on) => derive(facts(on), (f) => (f !== 'pending' && f.spaceGroup) || ''),
  eye: {
    shown: (on) => cellOf(on, (n) => n.visible),
    command: 'structure.show-unit-cell',
  },
  // hiding keeps the cell (its properties with it): ⋯ › Remove takes it away
  remove: { command: 'structure.remove-unit-cell', made: (on) => cellOf(on, () => true) },
  // v5's properties (Opacity, Quality, Ref, Attachment, the advanced ones) in the inspector
  view: lazyView(() => import('./scene-unit-cell-view.js').then((m) => m.UnitCellView), {
    what: "The unit cell's properties",
  }),
};
