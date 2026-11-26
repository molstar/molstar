/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings card's part view (viewer › Looks › Canvas settings): the card itself is a chunk loaded at its
// first open, mounted into the card's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';

/** Loads the card's chunk (once; a test or a host may load it ahead). */
export const loadCanvasCard = () => import('./canvas-card.js');

export const CanvasCardView: ViewRenderer<StructViewContext> = {
  mount(host, ctx, scope) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadCanvasCard().then((m) => {
      if (!gone) unmount = m.CanvasCard.mount(host, ctx, scope);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};
