/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's view with every part of its own drawn (shell §2.2) for `sizes.mjs`: what a host that mounts it loads first
// beside the models (`shell-parts.ts`); the drag's chunk, loaded by its first press, is not in it.
import { bandsView } from '../src/shell/band-view.js';
import { compactView } from '../src/shell/compact-view.js';
import { draggingView } from '../src/shell/dock-drag.js';
import { layersView } from '../src/shell/layers-view.js';
import type { PartView } from '../src/shell/part-view.js';
import { placementsView } from '../src/shell/placements-view.js';
import { railView } from '../src/shell/rail-view.js';
import { windowsView } from '../src/shell/windows-view.js';

export { ShellView } from '../src/shell/shell-view.js';
export const views: readonly PartView[] = [
  windowsView,
  bandsView,
  layersView,
  placementsView,
  railView,
  compactView,
  draggingView,
];
