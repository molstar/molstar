/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import vm from 'node:vm';
import { expect, it } from 'vitest';

// The viewer's service worker (`data/pwa/sw.js`), its version filled in as `scripts/deploy.js` does: the first
// occurrence only.
const source = readFileSync(new URL('../../data/pwa/sw.js', import.meta.url), 'utf8').replace(
  '__MOLSTAR_VERSION__',
  '6.0.0',
);

it("activated, it deletes the viewer's older caches, never another app's on the origin", async () => {
  const names = new Set(['molstar-viewer-5.4.2', 'molstar-viewer-6.0.0', 'other-app-v1', 'workbox-precache']);
  const listeners = {};
  vm.runInNewContext(source, {
    caches: { keys: async () => [...names], delete: async (name) => names.delete(name) },
    self: {
      addEventListener: (type, listener) => (listeners[type] = listener),
      clients: { claim: async () => {} },
    },
  });
  let done;
  listeners.activate({ waitUntil: (p) => (done = p) });
  await done;
  expect([...names]).toEqual(['molstar-viewer-6.0.0', 'other-app-v1', 'workbox-precache']);
});
