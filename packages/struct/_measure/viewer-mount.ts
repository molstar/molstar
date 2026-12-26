/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry of a scene in a page (viewer › Hosts › A scene in a page), measured by sizes.mjs.

import { createMVSBuilder, mount } from '@molstar/struct-viewer/mount';

export function show(element: HTMLElement) {
  return mount(element, createMVSBuilder());
}
