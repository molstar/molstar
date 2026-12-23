/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { draggingView } from '../dock-drag.js';
import type { ShellPart } from '../shell-part.js';

/**
 * Dragging a view to another place, and its menu form Move to (shell §3.10), as a part (shell §2.2). Without it a view
 * moves by its menu's own rows and the app's calls.
 */
export function dragging(): ShellPart {
  return { id: 'dragging', view: draggingView };
}
