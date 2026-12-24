/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The models of the shell's own parts beside the shell's (shell §2.2) for `sizes.mjs`: what they add to `shell-core.ts`.
// Models alone, as a host without a page takes them; the parts with their views are `shell-view.ts`.
import { bandsModel } from '../src/shell/bands.js';
import { layersModel } from '../src/shell/layers.js';
import { placementsModel } from '../src/shell/placements.js';
import type { ShellPart } from '../src/shell/shell-part.js';
import { windowsModel } from '../src/shell/windows.js';

export { ShellModel } from '../src/shell/shell-model.js';
export const parts: readonly ShellPart[] = [
  { id: 'windows', model: windowsModel },
  { id: 'bands', model: bandsModel },
  { id: 'layers', model: layersModel },
  { id: 'placements', model: placementsModel },
  { id: 'rail' },
  { id: 'compact' },
  { id: 'dragging' },
];
