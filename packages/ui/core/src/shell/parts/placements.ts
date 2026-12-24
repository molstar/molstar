/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { placementsModel } from '../placements.js';
import { placementsView } from '../placements-view.js';
import type { ShellPart } from '../shell-part.js';

/** Views placed on the stage (shell §2.1, Placements), as a part (shell §2.2): `ShellModel.placements`, `place`, `grid`. */
export function placements(): ShellPart {
  return { id: 'placements', model: placementsModel, view: placementsView };
}
