/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code a page's canvas needs, asked for before there is one (plugin › Canvas › Backends): a viewer calls it as it
// starts, so the code is on its way while the page is made. Nothing waits here: who needs the code asks as before.

import { type BackendChoice, backendsOf, type CanvasBackend } from './backend.js';

/** Asks for the backend tried first of `backends` for `choice`, and what writes the look to a view. */
export function requestViewCode(backends: readonly CanvasBackend[], choice?: BackendChoice): void {
  const first = backendsOf(backends, choice).find((d) => d.isAvailable());
  const backend = first && backends.find((b) => (b.id === 'webgpu') === (first.id === 'webgpu'));
  // a failure is said by who needs the code
  for (const asked of [backend?.request?.(), import('./view-props.js')]) asked?.catch(() => {});
}
