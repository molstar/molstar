/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The single-file viewer (viewer › The app; Prism's app.md §2): one ES module, every lazy part inlined, its images
// beside it in `images/`. A page imports it and runs it with no build step:
//   import { composeApp } from './struct-viewer.js';
//   const { plugin, viewer } = await composeApp(document.getElementById('app'), '?pdb=1cbs');

export { appPluginSpec, appPorts, appViewerSpec, composeApp } from './compose.js';
