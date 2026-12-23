/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { compactView } from '../compact-view.js';
import type { ShellPart } from '../shell-part.js';

/**
 * The compact mode (shell §3.7), as a part (shell §2.2): under `ShellOptions.compactWidth` the views show in a sheet, one at
 * a time. Without it the shell stays in its desktop mode at every width.
 */
export function compact(): ShellPart {
  return { id: 'compact', view: compactView };
}
