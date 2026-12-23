/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ShellPart } from '../shell-part.js';
import { windowsModel } from '../windows.js';
import { windowsView } from '../windows-view.js';

/** Windows over the main area (shell §2, Window geometry), as a part (shell §2.2). */
export function windows(): ShellPart {
  return { id: 'windows', model: windowsModel, view: windowsView };
}
