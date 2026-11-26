/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer-app`: the page (composition.md, The app). The composition is `compose.ts`'s, tested
// headless; this only finds the element and hands the result to the page's console (`window.molstar`).

import './index.html';
import { composeApp } from './compose.js';

async function start() {
  const app = document.getElementById('app');
  if (!app) return;
  const { plugin, viewer, loaded } = await composeApp(app, location.search);
  (window as unknown as { molstar: object }).molstar = { plugin, viewer };
  await loaded;
}

void start();
