/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Animation tab's part view (viewer › Animation): the panel is a chunk loaded at its first open, mounted into the
// tab's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadAnimationPanel = () => import('./animation-view.js');

export const AnimationView: ViewRenderer<StructViewContext> = {
  mount(host, ctx, scope) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadAnimationPanel().then((m) => {
      if (!gone) unmount = m.AnimationPanel.mount(host, ctx, scope);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};
