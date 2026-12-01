/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Extending page's Hello, lazy: the same command declared in a stub (what the menu, the keys and a host see before
// the code loads), and a `load()` that brings the eager part (`hello-extension.tsx`) in a chunk at the first run.

import type { LazyStructExtension } from '@molstar/struct-plugin';

export const HelloLazy: LazyStructExtension = {
  id: 'hello',
  title: 'Hello',
  stub: {
    // the commands move here, as data: no `run`; the declared effect lets the first run load and run in one step
    commands: [{ id: 'hello.count', title: 'Count what is loaded', category: 'Hello', effect: 'read' }],
  },
  // the chunk: imported only when `hello.count` first runs (or `plugin.extensions.load('hello')`)
  load: () => import('./hello-extension.js').then((m) => m.Hello),
};
