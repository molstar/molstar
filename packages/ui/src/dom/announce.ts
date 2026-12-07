/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The announcer (dom §7, the announcer): what a part says to assistive tech goes through one live region a politeness
// per container: the open modal the caller's element is in (`aria-modal="true"`, an open `dialog`), else the document's
// body. A region is changed only in the announcer's frame work: there its old messages go and the frame's words come,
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
   * The caller's element: the words go to a region in the open modal it is in (a reader outside a modal hears nothing
   * while one is open), and to its document. Default: the page's document, its body's region.
   */
  readonly from?: Element;
}

/** The attribute that marks the announcer's regions: its value is the politeness. */
export const AnnouncerAttribute = 'data-msui-announcer';

interface Pending {
  readonly text: string;
  readonly politeness: Politeness;
  /** Its callers' scopes: said while any is alive (`undefined`: no scope, always alive). */
  readonly scopes: (ViewScope | undefined)[];
  from: Element | undefined;
  /** Its region at the call was a modal's: a `from` gone by the frame (the modal closed) sends the words to the body. */
  inModal: boolean;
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
  if (!text) return;
  const scope = options?.scope ?? getScope();
  if (scope?.disposed) return;
  const politeness = options?.politeness ?? 'polite';
  const from = options?.from;
  // a repeat before the frame is said once: if any of its callers is still there, and where the latest asked
  let p: Pending | undefined;
  for (const q of pending) if (q.text === text && q.politeness === politeness) p = q;
  // the region is there before its words (one made with its words is not read): made now, empty
  const inModal = regionFor(from, politeness)?.parentElement !== from?.ownerDocument.body;
  if (p) {
    p.scopes.push(scope);
    if (from) {
      p.from = from;
      p.inModal = inModal;
    }
  } else pending.push({ text, politeness, scopes: [scope], from, inModal });
  if (!asked) {
    asked = true;
    requestFrameCallback(write);
  } else requestFrame(); // a tick asked on a clock that is gone (a test's fake timers) is asked again; else nothing
}

/** Runs the announcer's frame work now, not in the next frame (a test; a host that reads the region at once). */
export function flushAnnouncements(): void {
  write();
}

function alive(scopes: readonly (ViewScope | undefined)[]): boolean {
  for (const s of scopes) if (!s?.disposed) return true;
  return false;
}

/** The frame work: each region with words is emptied and given them, a node a message. */
function write(): void {
  asked = false;
  const list = pending;
  if (!list.length) return;
  pending = [];
  const written = new Set<HTMLElement>();
  for (const p of list) {
    // a caller gone from the page says nothing; one whose modal closed is heard in the body
    if (!alive(p.scopes) || (p.from && !p.from.isConnected && !p.inModal)) continue;
    const made = madeCount;
    const region = regionFor(p.from, p.politeness);
    if (!region) continue;
    if (madeCount !== made) {
      // a region made just now (its modal opened since the call): its words wait a frame, so they are read
      pending.push(p);
      if (!asked) {
        asked = true;
        requestFrameCallback(write);
      }
      continue;
    }
    if (!written.has(region)) {
      written.add(region);
      region.replaceChildren();
    }
    const line = region.ownerDocument.createElement('div');
    line.textContent = p.text;
    region.append(line);
  }
}

/**
 * Where `from`'s words go: the open modal it is in, across shadow roots (a reader outside it hears nothing while it is
 * open; a host's `showModal` makes the rest inert), else its document's body; a `from` gone (a modal closed before the
 * frame) is the page's body.
 */
function containerOf(from: Element | undefined): Element | undefined {
  for (let n: Element | null | undefined = from?.isConnected ? from : undefined; n; ) {
    const modal = n.closest('[aria-modal="true"], dialog[open]');
    if (modal) return modal;
    const root = n.getRootNode();
    n = root instanceof ShadowRoot ? root.host : null;
  }
  const doc = from?.isConnected ? from.ownerDocument : typeof document === 'undefined' ? undefined : document;
  return doc?.body ?? undefined;
}

/** Regions made so far (the frame work tells one it made from one it found). */
let madeCount = 0;

/** The container's one region of `politeness`: made on first use (never two), gone with its container. */
function regionFor(from: Element | undefined, politeness: Politeness): HTMLElement | undefined {
  const container = containerOf(from);
  if (!container) return undefined;
  for (const c of container.children) if (c.getAttribute(AnnouncerAttribute) === politeness) return c as HTMLElement;
  const el = container.ownerDocument.createElement('div');
  el.setAttribute(AnnouncerAttribute, politeness);
  el.setAttribute('role', politeness === 'assertive' ? 'alert' : 'status');
  el.setAttribute('aria-live', politeness);
  // visually hidden, still read: its own style, so it needs no sheet (the body may hold none of the package's)
  el.style.cssText = 'position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap';
  container.append(el);
  madeCount++;
  return el;
}
