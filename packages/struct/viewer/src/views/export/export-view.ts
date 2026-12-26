/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export tab's part view (viewer › Export): the panel is a chunk loaded at its first open, mounted into the tab's
// host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructPanelContext } from '../../spec.js';
import { lazyView } from '@molstar/ui/shell/view-host';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadExportPanel = () => import('./export-panel.js');

// a chunk that fails to load (a redeploy since the page opened, the network) says so: never an empty panel
export const ExportView: ViewRenderer<StructPanelContext> = lazyView(
  () => loadExportPanel().then((m) => m.ExportPanel),
  { what: 'The Export panel' },
);
