/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree page's part view (viewer › State tree): the page is a chunk loaded at its first open, mounted into the
// page's host once loaded; closed before then, nothing is mounted. The app's start carries none of it.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';
import { lazyView } from '@molstar/ui/shell/view-frame';

/** Loads the page's chunk (once; a test or a host may load it ahead). */
export const loadStateTreePage = () => import('./state-tree-page.js');

// a chunk that fails to load (a redeploy since the page opened, the network) says so: never an empty panel
export const StateTreeView: ViewRenderer<StructViewContext> = lazyView(
  () => loadStateTreePage().then((m) => m.StateTreePage),
  { what: 'The State tree' },
);
