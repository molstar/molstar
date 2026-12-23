/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { bands } from './parts/bands.js';
import { compact } from './parts/compact.js';
import { layers } from './parts/layers.js';
import { dragging } from './parts/dragging.js';
import { placements } from './parts/placements.js';
import { rail } from './parts/rail.js';
import type { ShellPart } from './shell-part.js';
import { windows } from './parts/windows.js';

/** Every part of the shell's own (shell §2.2), for an app that wants the whole shell: `new ShellModel({ parts: standardParts() })`. */
export function standardParts(): readonly ShellPart[] {
  return [windows(), bands(), layers(), placements(), rail(), compact(), dragging()];
}
