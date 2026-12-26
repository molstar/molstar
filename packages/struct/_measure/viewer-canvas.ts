/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the canvas alone (viewer › Hosts › The canvas alone), measured by sizes.mjs.

import { createStructCanvas } from '@molstar/struct-viewer/canvas';

export function show(element: HTMLElement) {
  return createStructCanvas(element, { loads: [{ kind: 'url', url: './model.cif' }] });
}
