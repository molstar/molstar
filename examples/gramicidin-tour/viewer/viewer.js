/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer the scene is made in: Mol*'s own, with Export › Web page.

import { AppExport } from '@molstar/app-builder-extension/struct-plugin';
import { AppExportViews } from '@molstar/app-builder-extension/struct-viewer';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { DefaultStructViewerSpec } from '@molstar/struct-viewer';
import { createStructViewerHost } from '@molstar/struct-viewer/host';

const base = DefaultStructViewerSpec();
globalThis.viewer = await createStructViewerHost('app', {
  // (Mol*'s files for an exported page are beside this one, in page/)
  pluginSpec: { ...DefaultStructPluginSpec(), extensions: [AppExport.with({ runtime: 'page' })] },
  viewerSpec: { ...base, extensions: [...(base.extensions ?? []), AppExportViews] },
  loads: [{ kind: 'url', url: './scene.molsx' }],
});
