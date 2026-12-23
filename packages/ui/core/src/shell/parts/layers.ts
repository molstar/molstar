/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { layersModel } from '../layers.js';
import { layersView } from '../layers-view.js';
import type { ShellPart } from '../shell-part.js';

/** A view in a card, a page or a modal over the layout (shell §3.6), as a part (shell §2.2). */
export function layers(): ShellPart {
  return { id: 'layers', model: layersModel, view: layersView };
}
