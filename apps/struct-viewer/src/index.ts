/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer-app`: the page (viewer › The app). The composition is `compose.ts`'s, tested
// headless; this only finds the element and hands the result to the page's console (`window.molstar`).

import './index.html';
// the tab's icon: the Mol* star outlined, the logo's colors around it (an SVG, an .ico for the rest)
import './favicon.ico';
import './favicon.svg';
// the hosts' example page (viewer › Hosts): two viewers by a call and the custom element, over `struct-viewer.js`
import './embedded.html';
import { composeApp } from './compose.js';

/** Where the deploy puts Mol*'s files for an exported page (`scripts/deploy.js`). */
const PageFiles = 'page';

async function start() {
  // when the app's code is in and evaluated: what `packages/struct/_measure/load.mjs` reads (as `struct-viewer:plugin`)
  performance.mark('struct-viewer:start');
  const app = document.getElementById('app');
  if (!app) return;
  let composed: Awaited<ReturnType<typeof composeApp>>;
  try {
    composed = await composeApp(app, location.search, { pageFiles: PageFiles });
  } finally {
    // the page's splash goes once the viewer is up (its canvas follows), and when it could not be made (what it says is not hidden)
    document.dispatchEvent(new Event('struct-viewer:ready'));
  }
  const { plugin, viewer, loaded } = composed;
  (window as unknown as { molstar: object }).molstar = { plugin, viewer };
  await loaded;
}

void start();
