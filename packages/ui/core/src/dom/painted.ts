/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from './host.js';

/** Given up after this (ms): a window that is covered, or a page in XR, may draw no frame. */
const GiveUpMs = 100;

/**
 * Resolves once what is set now is painted (dom §3): the next frame, which renders it, then a task, which comes after
 * the frame's paint. None where no frame will come (no page, a hidden tab): there is nothing to wait for. The page's
 * `painted` for a command manager (commands §4.7).
 */
export function pagePainted(): Promise<void> | undefined {
  if (typeof document === 'undefined' || document.hidden) return undefined;
  return new Promise((resolve) => {
    const late = DomHost.setTimeout(resolve, GiveUpMs);
    DomHost.requestAnimationFrame(() => {
      DomHost.setTimeout(() => {
        DomHost.clearTimeout(late);
        resolve();
      }, 0);
    });
  });
}
