/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with a panel over a canvas alone (viewer › Hosts › Panels alone), measured by sizes.mjs.

import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createStructUi } from '@molstar/struct-viewer/ui';

export async function show(element: HTMLElement, panel: HTMLElement) {
  const { plugin } = await createStructCanvas(element, { loads: [{ kind: 'url', url: './model.cif' }] });
  return createStructUi(plugin).mount('core.tab.export', panel);
}
