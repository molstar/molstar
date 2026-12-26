/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry of a script in a page (command language › Scripts), measured by sizes.mjs.

import { mount, pymol } from '@molstar/command-language-extension/mount';

export function show(element: HTMLElement) {
  return mount(element, pymol('fetch 1cbs; as cartoon'));
}
