/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { bandsView } from '../band-view.js';
import { bandsModel } from '../bands.js';
import type { ShellPart } from '../shell-part.js';

// the folded bands' buttons where the app places them (`band.foldTo: 'app'`; shell §2.1, Bands)
export { FoldedBands } from '../band-view.js';

/** The bands along the content's edges (shell §2.1, Bands), as a part (shell §2.2): `ShellModel.bands`. */
export function bands(): ShellPart {
  return { id: 'bands', model: bandsModel, view: bandsView };
}
