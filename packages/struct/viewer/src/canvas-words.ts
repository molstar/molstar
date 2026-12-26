/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is said of a canvas that could not be made, or that has no room (viewer › Ports › Canvas host): plain text, no UI,
// for the viewer's stage and the canvas alone.

import type { CodedError } from '@molstar/struct-plugin';
import { ViewerRoot } from './root.js';

/** What went wrong in a sentence: the plugin's words, then the engine's reason. */
export function canvasMessage(e: CodedError): string {
  return e.detail ? `${e.message}: ${e.detail}` : e.message;
}

/** An element as a page's author finds it: its tag, id and classes. */
const named = (el: Element) =>
  el.tagName.toLowerCase() + (el.id ? `#${el.id}` : '') + [...el.classList].map((c) => `.${c}`).join('');

/** The element the page gave: the viewer's host for its stage's canvas, else the container itself. */
function given(container: HTMLElement): Element {
  const root = container.closest(`[${ViewerRoot}]`);
  return root?.parentElement ?? (root?.getRootNode() as Partial<ShadowRoot> | undefined)?.host ?? container;
}

/**
 * Says in the console, and to `warn` (the plugin's issues), that the page's element has no width or height, so nothing
 * is drawn: a mistake of the page's CSS, for who writes it. Not of one that is hidden or not in the page yet.
 */
export function sayNoSize(container: HTMLElement, warn?: (message: string) => void): void {
  const el = given(container);
  if (el.getClientRects().length === 0) return;
  const { width, height } = el.getBoundingClientRect();
  if (width > 0 && height > 0) return;
  const side = height > 0 ? 'width' : 'height';
  const message = `<${named(el)}> is ${Math.round(width)} × ${Math.round(height)} px, so nothing is drawn: give it a ${side} (CSS, "${side}: 400px"). It draws once it has one.`;
  console.warn(`Struct*: ${message}`, el);
  warn?.(message);
}
