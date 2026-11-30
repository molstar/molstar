/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Unit cell row (viewer › Scene › Extras): a structure with a crystal cell gets a row in Extras, off until its
// eye is pressed (`structure.show-unit-cell`); a structure without a cell has none. A Scene other row part like an
// extension's.

import { derive } from '@molstar/core/reactive';
import { UnitCellTag } from '@molstar/struct-plugin';
import type { SceneOtherRowOn, SceneOtherRowPart } from '../../spec.js';

export const UnitCellRowId = 'core.other.unit-cell';

const facts = (on: SceneOtherRowOn) => on.plugin.models.scene.facts(on.structure);

/** The Unit cell row: shown while the structure has a crystal cell; its eye shows the cell the command makes. */
export const UnitCellRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: UnitCellRowId,
  label: 'Unit cell',
  icon: 'box',
  when: (on) => derive(facts(on), (f) => f !== 'pending' && f.spaceGroup !== undefined),
  line: (on) => derive(facts(on), (f) => (f !== 'pending' && f.spaceGroup) || ''),
  eye: {
    shown: (on) =>
      derive(on.plugin.models.scene.roots, (roots) =>
        roots.some((n) => n.kind === 'shape' && n.visible && n.tags.includes(UnitCellTag(on.structure))),
      ),
    command: 'structure.show-unit-cell',
  },
};
