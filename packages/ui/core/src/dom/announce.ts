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
import { getScope, whenNoRoots } from './scope.js';

/** How a message interrupts: `polite` waits for the reader to finish; `assertive` interrupts it (an error). */
export type Politeness = 'polite' | 'assertive';

/** What owns words: a view's scope, or any owner with the same flag (a mount's life). */
export interface AnnounceOwner {
  readonly disposed: boolean;
}

export interface AnnounceOptions {
  /** `polite` by default. */
  readonly politeness?: Politeness;
  /** Whose words: nothing is said once it is disposed, also one disposed before the frame. Default: the current scope. */
  readonly scope?: AnnounceOwner;
  /**
   * The caller's element: it picks the document (and the shadow roots it is in) whose topmost live modal, else body,
   * holds the words. Default: the page's document.
   */
  readonly from?: Element;
}

/** The attribute that marks the announcer's regions: its value is the politeness. */
export const AnnouncerAttribute = 'data-msui-announcer';

interface Pending {
  readonly text: string;
  readonly politeness: Politeness;
  /** Its callers' owners, each once (a hidden tab's repeats add none): said while any is alive (`undefined`: none). */
  readonly owners: Set<AnnounceOwner | undefined>;
  /** The latest caller's element: where the words go is decided again at the frame (a modal may have closed). */
  from: Element | undefined;
}

/** The words asked for since the last frame work, in order. */
let pending: Pending[] = [];
let asked = false;

// A test setup's resets (`vitest.setup.ts`: run when a file ends): words a file asked for and never flushed are dropped,
// so a later file of the worker does not hear them; absent in apps
const TestResets = Symbol.for('molstar.test.resets');
(globalThis as { [TestResets]?: Set<() => void> })[TestResets]?.add(() => {
  pending = [];
  asked = false;
});

function ask(): void {
  if (asked) return void requestFrame(); // a tick asked on a clock that is gone (fake timers) is asked again
  asked = true;
  requestFrameCallback(write);
}

/**
 * Says `text` to assistive tech (dom §7, the announcer), politely unless `assertive` is asked for, in the next frame.
 * Nothing is said for empty words (trimmed), without a document, or once every caller's scope is disposed.
 */
export function announce(text: string, options?: AnnounceOptions): void {
  text = text.trim();
  const scope = options?.scope ?? getScope();
  const politeness = options?.politeness ?? 'polite';
  const from = options?.from;
  // the region is there before its words (one made with its words is not read): made now, empty
  if (!text || scope?.disposed || !regionIn(containerOf(from), politeness)) return;
  // the same words of the same politeness again before the frame are said once: while any caller lives, where the
  // latest caller's words go
  const p = pending.find((q) => q.text === text && q.politeness === politeness);
  if (p) {
    p.owners.add(scope);
    p.from = from;
  } else pending.push({ text, politeness, owners: new Set([scope]), from });
  ask();
}

/**
 * Runs the announcer's frame work now, not in the next frame, and the work a region it made deferred (a test; a host
 * that reads the region at once).
 */
export function flushAnnouncements(): void {
  write();
  if (pending.length) write();
}

function alive(owners: Set<AnnounceOwner | undefined>): boolean {
  for (const o of owners) if (!o?.disposed) return true;
  return false;
}

/**
 * The frame work: where each message goes is decided now (the modal it was asked for may have closed: the next live
 * one, else the body); those regions are emptied, then given their words, a node a message. A region the work has to
 * make waits a frame with its words, so they are read.
 */
function write(): void {
  asked = false;
  const list: [HTMLElement, string][] = [];
  const later: Pending[] = [];
  for (const p of pending) {
    if (!alive(p.owners)) continue;
    const container = containerOf(p.from);
    const region = regionIn(container, p.politeness, false);
    if (region) list.push([region, p.text]);
    else if (regionIn(container, p.politeness)) later.push(p);
  }
  pending = later;
  if (later.length) ask();
  for (const [region] of list) region.replaceChildren();
  for (const [region, text] of list) {
    const line = region.ownerDocument.createElement('div');
    line.textContent = text;
    region.append(line);
  }
}

/** Whether `el` is a live modal: shown (not hidden, not `display: none`), not inert or in an inert part (a closing one). */
function live(el: Element): boolean {
  for (let n: Element | null = el; n; ) {
    if (n.closest('[hidden], [inert]')) return false;
    const root = n.getRootNode();
    n = root instanceof ShadowRoot ? root.host : null;
  }
  const check = (el as Element & { checkVisibility?(): boolean }).checkVisibility;
  if (check) return check.call(el);
  for (let n: Element | null = el; n; n = n.parentElement ?? ((n.getRootNode() as ShadowRoot).host || null))
    if (getComputedStyle(n).display === 'none') return false;
  return true;
}

/** A `dialog` opened modally (`showModal`: in the top layer, `:modal`); false where the platform has no `:modal`. */
function inTopLayer(el: Element): boolean {
  try {
    return el.matches(':modal');
  } catch {
    return false;
  }
}

/**
 * Where the words go: the topmost live modal, whether or not the caller is in it: a reader outside it hears nothing
 * while it is open (VoiceOver prunes the rest; a `showModal` dialog makes it inert), and the person is in it. A
 * `showModal` dialog (the top layer) over any other; else the last `aria-modal="true"` in tree order (the one opened
 * last); a `show()` dialog is no modal. `from` picks the document and the shadow roots it is in, searched innermost
 * first; no live modal, the document's body.
 */
function containerOf(from: Element | undefined): Element | undefined {
  const doc = from?.isConnected ? from.ownerDocument : typeof document === 'undefined' ? undefined : document;
  for (let root: Node | undefined = from?.isConnected ? from.getRootNode() : doc; root; ) {
    let top: Element | undefined;
    let aria: Element | undefined;
    for (const el of (root as ParentNode).querySelectorAll('[aria-modal="true"], dialog[open]')) {
      if (!live(el)) continue;
      if (el.localName === 'dialog' && inTopLayer(el)) top = el;
      else if (el.getAttribute('aria-modal') === 'true') aria = el;
    }
    if (top ?? aria) return top ?? aria;
    root = root instanceof ShadowRoot ? root.host.getRootNode() : undefined;
  }
  return doc?.body ?? undefined;
}

/** The container's one region of `politeness`: made on first use (never two, unless `make` is false), gone with it. */
function regionIn(container: Element | undefined, politeness: Politeness, make = true): HTMLElement | undefined {
  if (!container) return undefined;
  for (const c of container.children) if (c.getAttribute(AnnouncerAttribute) === politeness) return c as HTMLElement;
  if (!make) return undefined;
  const el = container.ownerDocument.createElement('div');
  el.setAttribute(AnnouncerAttribute, politeness);
  el.setAttribute('role', politeness === 'assertive' ? 'alert' : 'status');
  el.setAttribute('aria-live', politeness);
  // visually hidden, still read: its own style, so it needs no sheet (the body may hold none of the package's); fixed at
  // the top, so it adds nothing to what the page scrolls
  el.style.cssText =
    'position:fixed;top:0;left:0;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap';
  container.append(el);
  whenNoRoots(() => {
    el.remove();
    // words not said yet go with it: the frame work after would make the region again, with no root left to take it
    pending = [];
  });
  return el;
}
