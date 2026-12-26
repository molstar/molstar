/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { LoadOnce } from '@molstar/ui/load-once';
import type { HoverCardLens, HoverCardPort, HoverCardPortFactory } from './hover-card.js';

// The hover card's default adapter (_spec/composition.md "Ports", Hover card): a thin port; its DOM (`hover-card-dom.ts`,
// with `@molstar/ui`'s floating rule) is a lazy chunk, asked for as the pointer comes onto the canvas (a card waits for
// its rest, `restMs`: the chunk is there by then) and at the latest by the first card.

/** `@molstar/ui`'s card over the canvas, loaded as the pointer first comes onto it. */
export function hoverCardOverlay(options: { readonly maxWidth?: number } = {}): HoverCardPortFactory {
  return lazyCard(() => import('./hover-card-dom.js').then((m) => m.cardDomPort(options)));
}

/** @internal The thin port over the card's code, `from`: a load that failed is tried again by the next card. */
export function lazyCard(from: () => Promise<(container: HTMLElement) => HoverCardPort>): HoverCardPortFactory {
  return (container) => {
    if (!container) return { show() {}, hide() {} };
    let port: HoverCardPort | undefined;
    // the latest show waits for the chunk; a hide or a dispose before it lands drops it
    let waiting: Parameters<HoverCardPort['show']> | undefined;
    let lens: HoverCardLens | undefined;
    let gone = false;
    let loading: Promise<void> | undefined;
    const code = new LoadOnce(from);
    const load = () => {
      const landing = code.load().then((make) => {
        if (gone || port) return;
        port = make(container);
        if (lens) port.lens?.(lens);
        if (waiting) port.show(...waiting);
        waiting = lens = undefined;
      });
      loading = landing;
      // over, it holds back no `settle`
      const done = () => {
        if (loading === landing) loading = undefined;
      };
      landing.then(done, done);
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
      lens(l) {
        if (port) return port.lens?.(l);
        lens = l;
        if (l) load();
      },
      loaded: async () => loading,
      dispose() {
        gone = true;
        container.removeEventListener('pointerenter', load);
        port?.dispose?.();
      },
    };
  };
}
