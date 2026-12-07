/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The announcer (dom §7, the announcer): what a part says to assistive tech goes through one live region a politeness
// per document, made on first use at the body's end, visually hidden by its own style (no stylesheet needed: a page
// that adopted none still hides it). A call empties the region at once and writes its words in the next frame, each
// message a node of its own: the region exists before its words (a region made with its words is not read) and the
// same words again are a new node, said again. Several calls in a frame are said together, a repeat in it once (its
// words trimmed: a model's trailing no-break space, its own way of saying a repeat again, is the same words).

import { cancelFrameCallback, requestFrameCallback } from './frame.js';
import { getScope, type ViewScope } from './scope.js';

/** How a message interrupts: `polite` waits for the reader to finish; `assertive` interrupts it (an error). */
export type Politeness = 'polite' | 'assertive';

export interface AnnounceOptions {
  /** `polite` by default. */
  readonly politeness?: Politeness;
  /** Whose words: nothing is said once it is disposed, also one disposed before the frame. Default: the current scope. */
  readonly scope?: ViewScope;
  /** The document to say it in (a part in another window's); default the page's. */
  readonly document?: Document;
}

/** The attribute that marks the announcer's regions: its value is the politeness. */
export const AnnouncerAttribute = 'data-msui-announcer';

/** Visually hidden, still read: the region's own style, so it needs no sheet. */
const Hidden =
  'position:absolute;width:1px;height:1px;margin:-1px;padding:0;border:0;overflow:hidden;clip-path:inset(50%);white-space:nowrap';

interface Pending {
  readonly text: string;
  readonly scope: ViewScope | undefined;
}

/** The messages of the frame, by region: written at the frame's tick. */
const pending = new Map<HTMLElement, Pending[]>();
let frame: number | undefined;

/**
 * Says `text` to assistive tech (dom §7, the announcer), politely unless `assertive` is asked for, in the next frame.
 * Nothing is said for empty words, without a document, or for a disposed scope.
 */
export function announce(text: string, options?: AnnounceOptions): void {
  text = text.trim();
  if (!text) return;
  const scope = options?.scope ?? getScope();
  if (scope?.disposed) return;
  const doc = options?.document ?? (typeof document === 'undefined' ? undefined : document);
  if (!doc?.body) return;
  const region = regionOf(doc, options?.politeness ?? 'polite');
  let list = pending.get(region);
  if (!list) {
    list = [];
    pending.set(region, list);
    // emptied now, written in the frame: the words are an addition, said even when they are the last ones again
    region.textContent = '';
  }
  // a repeat in the frame said once, for its latest caller (an earlier one may be gone by the frame)
  for (let i = 0; i < list.length; i++) {
    if (list[i].text !== text) continue;
    list[i] = { text, scope };
    return;
  }
  list.push({ text, scope });
  // asked again on each call: a frame asked on a clock that is gone (a test's fake timers) is asked anew
  if (frame !== undefined) cancelFrameCallback(frame);
  frame = requestFrameCallback(write);
}

/** Writes what is pending now, not in the next frame (a test; a host that reads the region at once). */
export function flushAnnouncements(): void {
  if (frame !== undefined) cancelFrameCallback(frame);
  write();
}

/** The announcer's region of `politeness` in `doc`, if made (a test reads what was said). */
export function announcerRegion(politeness: Politeness = 'polite', doc: Document = document): HTMLElement | undefined {
  return doc.body?.querySelector<HTMLElement>(`:scope > [${AnnouncerAttribute}="${politeness}"]`) ?? undefined;
}

function write(): void {
  frame = undefined;
  for (const [region, list] of pending) {
    // a region removed meanwhile (a test's emptied document) says nothing
    if (!region.isConnected) continue;
    for (const p of list) {
      if (p.scope?.disposed) continue;
      const line = region.ownerDocument.createElement('div');
      line.textContent = p.text;
      region.append(line);
    }
  }
  pending.clear();
}

/** The document's one region of `politeness`: made on first use (never two), again when it was removed. */
function regionOf(doc: Document, politeness: Politeness): HTMLElement {
  const found = announcerRegion(politeness, doc);
  if (found) return found;
  const el = doc.createElement('div');
  el.setAttribute(AnnouncerAttribute, politeness);
  el.setAttribute('role', politeness === 'assertive' ? 'alert' : 'status');
  el.setAttribute('aria-live', politeness);
  el.style.cssText = Hidden;
  doc.body.append(el);
  return el;
}
