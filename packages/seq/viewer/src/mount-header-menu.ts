/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { LoadOnce } from '@molstar/ui/load-once';
import type {
  HeaderMenuPort,
  HeaderMenuPortFactory,
  HeaderPartsPort,
  HeaderPartsPortFactory,
} from './header-entries.js';

// The headers' DOM adapters (_spec/composition.md "Ports", Header menu and Header parts): what the default spec names is a
// thin port; its DOM (`@molstar/ui`'s context menu, buttons and icons: `header-menu-dom.ts`, `header-parts-dom.ts`) is
// a lazy chunk loaded at the menu's first open and at a host's first parts, as the mmCIF runtime is. Why: the hover
// path's slots and chips are drawn on the canvas; the menu's DOM is needed only once someone asks for it. A load that failed is tried again
// by the next press (the parts: by their next update), and a view settles without it.

/** `@molstar/ui`'s context menu over the canvas, loaded at its first open. */
export function headerMenuOverlay(): HeaderMenuPortFactory {
  return lazyMenu(() => import('./header-menu-dom.js').then((m) => m.contextMenuPort()));
}

/** `@molstar/ui` buttons over the headers' boxes, loaded at their first update. */
export function headerPartsDom(): HeaderPartsPortFactory {
  return lazyParts(() => import('./header-parts-dom.js').then((m) => m.partsDomPort()));
}

/** @internal The thin port over the menu's code, `from`: a load that failed is tried again by the next open. */
export function lazyMenu(from: () => Promise<(container: HTMLElement) => HeaderMenuPort>): HeaderMenuPortFactory {
  return (container) => {
    if (!container) return { show() {}, hide() {} };
    let port: HeaderMenuPort | undefined;
    // the latest show waits for the chunk; a hide or a dispose before it lands drops it
    let asked = 0;
    let gone = false;
    const landing = landingOf(from, (make) => {
      port ??= make(container);
    });
    return {
      show(menu, place, behavior) {
        const n = ++asked;
        if (port) return port.show(menu, place, behavior);
        landing.load().then(
          () => {
            if (n === asked && !gone) port?.show(menu, place, behavior);
          },
          () => undefined,
        );
      },
      hide() {
        asked++;
        port?.hide();
      },
      loaded: () => landing.now(),
      dispose() {
        gone = true;
        port?.dispose?.();
      },
    };
  };
}

/** @internal The thin port over the parts' code, `from`: a load that failed is tried again by the next update. */
export function lazyParts(
  from: () => Promise<(...args: Parameters<HeaderPartsPortFactory>) => HeaderPartsPort>,
): HeaderPartsPortFactory {
  return (container, behavior) => {
    let port: HeaderPartsPort | undefined;
    // the last parts asked for before the chunk lands
    let last: Parameters<HeaderPartsPort['update']>[0] | undefined;
    let gone = false;
    const landing = landingOf(from, (make) => {
      port ??= make(container, behavior);
    });
    return {
      update(parts) {
        last = parts;
        if (port) return port.update(parts);
        landing.load().then(
          () => {
            if (!gone && last) port?.update(last);
          },
          () => undefined,
        );
      },
      loaded: () => landing.load(),
      focus(target) {
        port?.focus?.(target);
      },
      dispose() {
        gone = true;
        port?.dispose?.();
      },
    };
  };
}

/** A chunk's load and what is made of it (`made`), once; `now`: the load in flight, none once it landed or failed. */
function landingOf<T>(from: () => Promise<T>, made: (value: T) => void) {
  const code = new LoadOnce(from);
  let flying: Promise<void> | undefined;
  return {
    load(): Promise<void> {
      if (flying) return flying;
      const landing = code.load().then(made);
      flying = landing;
      const done = () => {
        if (flying === landing) flying = undefined;
      };
      landing.then(done, done);
      return landing;
    },
    now: (): Promise<void> | undefined => flying,
  };
}
