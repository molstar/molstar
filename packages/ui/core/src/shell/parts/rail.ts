/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { railView } from '../rail-view.js';
import type { ShellPart } from '../shell-part.js';

/**
 * The rail (shell §3.2), as a part (shell §2.2): the strip of the right column's views' buttons and the app's items. Without
 * it the right column folds to an edge as the left does, always shown.
 */
export function rail(): ShellPart {
  return { id: 'rail', view: railView };
}
