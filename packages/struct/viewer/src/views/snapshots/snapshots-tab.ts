/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab's part view (viewer › Snapshots): the panel is a chunk loaded at its first open, mounted into the
// tab's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadSnapshotsPanel = () => import('./snapshots-view.js');

export const SnapshotsView: ViewRenderer<StructViewContext> = {
  mount(host, ctx, scope) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadSnapshotsPanel().then((m) => {
      if (!gone) unmount = m.SnapshotsPanel.mount(host, ctx, scope);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};
