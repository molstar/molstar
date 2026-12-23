/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { HoverCardPort, HoverCardPortFactory } from './hover-card.js';

// The hover card's default adapter (_spec/composition.md "Ports", Hover card): a thin port; its DOM (`hover-card-dom.ts`,
// with `@molstar/ui`'s floating rule) is a lazy chunk, asked for as the pointer comes onto the canvas (a card waits for
// its rest, `restMs`: the chunk is there by then) and at the latest by the first card.

/** `@molstar/ui`'s card over the canvas, loaded as the pointer first comes onto it. */
export function hoverCardOverlay(options: { readonly maxWidth?: number } = {}): HoverCardPortFactory {
  return (container) => {
    if (!container) return { show() {}, hide() {} };
    let port: HoverCardPort | undefined;
    let loading: Promise<HoverCardPort> | undefined;
    // the latest show waits for the chunk; a hide or a dispose before it lands drops it
    let waiting: Parameters<HoverCardPort['show']> | undefined;
    let gone = false;
    const load = () => {
      loading ??= import('./hover-card-dom.js').then((m) => {
        port = m.cardDomPort(options)(container);
        if (gone) port.dispose?.();
        else if (waiting) port.show(...waiting);
        waiting = undefined;
        return port;
      });
    };
    container.addEventListener('pointerenter', load, { once: true });
    return {
      show(...card) {
        if (port) return port.show(...card);
        waiting = card;
        load();
      },
      hide() {
        waiting = undefined;
        port?.hide();
      },
      loaded: async () => {
        await loading;
      },
      dispose() {
        gone = true;
        container.removeEventListener('pointerenter', load);
        port?.dispose?.();
      },
    };
  };
}
