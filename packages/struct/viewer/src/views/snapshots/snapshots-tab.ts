/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab's part view (viewer › Snapshots): the panel is a chunk loaded at its first open, mounted into the
// tab's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';
import { lazyView } from '@molstar/ui/shell/view-frame';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadSnapshotsPanel = () => import('./snapshots-view.js');

// a chunk that fails to load (a redeploy since the page opened, the network) says so: never an empty panel
export const SnapshotsView: ViewRenderer<StructViewContext> = lazyView(
  () => loadSnapshotsPanel().then((m) => m.SnapshotsPanel),
  { what: 'The Snapshots panel' },
);
