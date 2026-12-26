/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Unit cell row (viewer › Scene › Extras): a structure with a crystal cell gets a row in Extras, off until its
// eye is pressed (`structure.show-unit-cell`); a structure without a cell has none. One cell a model. A Scene other row
// part like an extension's; the cell it made is its `node`, v5's properties of it the inspector's form.

import { derive } from '@molstar/core/reactive';
import type { SceneOtherRowOn, SceneOtherRowPart } from '../../spec.js';

export const UnitCellRowId = 'core.other.unit-cell';

const facts = (on: SceneOtherRowOn) => on.plugin.models.scene.facts(on.structure);

/**
 * The structure's cell, drawn or hidden: one cell per model, tagged or not (a preset's, a session's), the shape that owns
 * the structure's model.
 */
const cellOf = (on: SceneOtherRowOn) =>
  derive([on.plugin.models.scene.roots, on.plugin.models.scene.node(on.structure)], (roots, s) =>
    s?.model === undefined ? undefined : roots.find((n) => n.owned && n.model === s.model),
  );

/** The Unit cell row: shown while the structure has a crystal cell; its eye shows the cell the command makes. */
export const UnitCellRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: UnitCellRowId,
  label: 'Unit cell',
  icon: 'box',
  about: "The box of the crystal's lattice, from the file",
  when: (on) => derive(facts(on), (f) => f !== 'pending' && f.spaceGroup !== undefined),
  line: (on) => derive(facts(on), (f) => (f !== 'pending' && f.spaceGroup) || ''),
  eye: {
    shown: (on) => derive(cellOf(on), (n) => !!n?.visible),
    command: 'structure.show-unit-cell',
  },
  node: (on) => derive(cellOf(on), (n) => n?.id),
  // hiding keeps the cell (its properties with it): ⋯ › Remove takes it away
  remove: { command: 'structure.remove-unit-cell', made: (on) => derive(cellOf(on), (n) => !!n) },
};
