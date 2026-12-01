/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The single-file viewer (viewer › The app; Prism's app.md §2): one ES module, every lazy part inlined, its images
// beside it in `images/`. A page imports it and runs it with no build step:
//   import { composeApp } from './struct-viewer.js';
//   const { plugin, viewer } = await composeApp(document.getElementById('app'), '?pdb=1cbs');
// or embeds viewers in its own elements (viewer › Hosts):
//   const a = await createViewer('left', { options: { panel: 'hidden' }, loads: [{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }] });

//   defineElement(); // then <struct-viewer pdb="1cbs" hide-controls></struct-viewer>

export {
  appPluginSpec,
  appPorts,
  appViewerParts,
  appViewerSpec,
  composeApp,
  createViewer,
  defineElement,
} from './compose.js';
