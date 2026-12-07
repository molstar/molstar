/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The announcer (dom §7, the announcer): what a part says to assistive tech goes through one live region a politeness
// per container: the topmost open modal of the caller's document (`aria-modal="true"`, an open `dialog`), else the
// document's body. A region is changed only in the announcer's frame work: there its old messages go and the frame's words come,
// each message a node of its own (an addition: the same words again are said again). Words asked for after the work
// (a frame-lane effect in the same tick) wait for the next frame, never wiping what was just written.

import { requestFrame, requestFrameCallback } from './frame.js';
import { getScope, type ViewScope } from './scope.js';

/** How a message interrupts: `polite` waits for the reader to finish; `assertive` interrupts it (an error). */
export type Politeness = 'polite' | 'assertive';

export interface AnnounceOptions {
  /** `polite` by default. */
  readonly politeness?: Politeness;
  /** Whose words: nothing is said once it is disposed, also one disposed before the frame. Default: the current scope. */
  readonly scope?: ViewScope;
  /**
   * The caller's element: it picks the document (and the shadow roots it is in) whose topmost open modal, else body,
   * holds the words. Default: the page's document.
   */
  readonly from?: Element;
}

/** The attribute that marks the announcer's regions: its value is the politeness. */
export const AnnouncerAttribute = 'data-msui-announcer';

interface Pending {
  readonly text: string;
  /** Its callers' scopes: said while any is alive (`undefined`: no scope, always alive). */
  readonly scopes: (ViewScope | undefined)[];
  /** The region made at the call, the latest caller's: gone by the frame (its modal closed), nothing is said. */
  region: HTMLElement;
}

/** The words asked for since the last frame work, in order. */
let pending: Pending[] = [];
let asked = false;

/**
 * Says `text` to assistive tech (dom §7, the announcer), politely unless `assertive` is asked for, in the next frame.
 * Nothing is said for empty words (trimmed), without a document, or once every caller's scope is disposed.
 */
export function announce(text: string, options?: AnnounceOptions): void {
  text = text.trim();
  const scope = options?.scope ?? getScope();
  // the region is there before its words (one made with its words is not read): made now, empty
  const region = text && !scope?.disposed ? regionIn(containerOf(options?.from), options?.politeness) : undefined;
  if (!region) return;
  // the same words again before the frame are said once: while any caller lives, in the latest caller's region
  const p = pending.find((q) => q.text === text);
  if (p) {
    p.scopes.push(scope);
    p.region = region;
  } else pending.push({ text, scopes: [scope], region });
  if (asked) return void requestFrame(); // a tick asked on a clock that is gone (fake timers) is asked again
  asked = true;
  requestFrameCallback(write);
}

/** Runs the announcer's frame work now, not in the next frame (a test; a host that reads the region at once). */
export function flushAnnouncements(): void {
  write();
}

/** The frame work: each region with words is emptied, then given them, a node a message. */
function write(): void {
  asked = false;
  const list = pending.filter((p) => p.region.isConnected && p.scopes.some((s) => !s?.disposed));
  pending = [];
  for (const p of list) p.region.replaceChildren();
  for (const p of list) {
    const line = p.region.ownerDocument.createElement('div');
    line.textContent = p.text;
    p.region.append(line);
  }
}

/**
 * Where the words go: the topmost open modal (`aria-modal="true"`, an open `dialog`; the last in the tree order, the
 * one opened last), whether or not the caller is in it: a reader outside it hears nothing while it is open (VoiceOver
 * prunes the rest; a host's `showModal` makes it inert), and the person is in it. `from` picks the document and the
 * shadow roots it is in, searched innermost first; no open modal, the document's body.
 */
function containerOf(from: Element | undefined): Element | undefined {
  const doc = from?.isConnected ? from.ownerDocument : typeof document === 'undefined' ? undefined : document;
  for (let root: Node | undefined = from?.isConnected ? from.getRootNode() : doc; root; ) {
    const open = (root as ParentNode).querySelectorAll('[aria-modal="true"], dialog[open]');
    if (open.length) return open[open.length - 1];
    root = root instanceof ShadowRoot ? root.host.getRootNode() : undefined;
  }
  return doc?.body ?? undefined;
}

/** The container's one region of `politeness`: made on first use (never two), gone with it. */
function regionIn(container: Element | undefined, politeness: Politeness = 'polite'): HTMLElement | undefined {
  if (!container) return undefined;
  for (const c of container.children) if (c.getAttribute(AnnouncerAttribute) === politeness) return c as HTMLElement;
  const el = container.ownerDocument.createElement('div');
  el.setAttribute(AnnouncerAttribute, politeness);
  el.setAttribute('role', politeness === 'assertive' ? 'alert' : 'status');
  el.setAttribute('aria-live', politeness);
  // visually hidden, still read: its own style, so it needs no sheet (the body may hold none of the package's)
  el.style.cssText = 'position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap';
  container.append(el);
  return el;
}
