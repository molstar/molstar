/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a floating part is tied to, followed (popover §3): told when it moves, is resized or leaves the document. No
// layout is read while nothing moves: an IntersectionObserver whose box is the anchor's own says that it left it.

import { frames, observeResize, on, onRemoved, requireScope } from '../../dom/index.js';

export interface AnchorFollow {
  /** It moved, or was resized: its box is read again by the caller. */
  moved(): void;
  /** It left the document (its row removed, its view closed). */
  gone(): void;
}

/** The frames an anchor stands still before it is no longer read in each. */
const StillFrames = 3;

/** Where the shares of an anchor that shows lie: a crossing of any says that it moved under what clips it. */
const Shares = [0, 0.25, 0.5, 0.75, 1];

/** The documents and shadow roots `el` is in, its own first: a scroll inside a shadow root is told to that root alone. */
export function treesOf(el: Element): Node[] {
  const trees: Node[] = [];
  for (let root: Node | undefined = el.getRootNode(); root; root = (root as Partial<ShadowRoot>).host?.getRootNode())
    trees.push(root);
  return trees;
}

/** Whether `outer` holds `el`, across shadow roots (a document holds all in it). */
export function holdsAcross(outer: Node, el: Element): boolean {
  for (let n: Element | undefined = el; n; n = (n.getRootNode() as Partial<ShadowRoot>).host)
    if (outer.contains(n)) return true;
  return false;
}

/**
 * Listens to the scrolls that move `el` (its page's, or a scroller's around it, in any shadow root), in the current
 * scope: `fn` in the capture phase, never for a scroll of another part of the page. `now`: the element in `el`'s place
 * where it was drawn anew.
 */
export function onScrolled(el: Element, fn: (e: Event) => void, now: () => Element = () => el): void {
  const heard = (e: Event) => {
    // the window's own is the page's
    if (!(e.target instanceof Node) || holdsAcross(e.target, now())) fn(e);
  };
  for (const tree of treesOf(el)) on((tree as Document).defaultView ?? tree, 'scroll', heard, { capture: true });
}

/** Follows `anchor` in the current scope: `moved` and `gone` as they happen. */
export function followAnchor(anchor: Element, told: AnchorFollow): void {
  const scope = requireScope('followAnchor');
  onRemoved(anchor, told.gone);
  onScrolled(anchor, told.moved);
  observeResize(anchor, told.moved);
  let x = 0;
  let y = 0;
  let still = 0;
  /** Reads its place; true when it moved since the last read. */
  const read = () => {
    const r = anchor.getBoundingClientRect();
    if (r.left === x && r.top === y) return false;
    x = r.left;
    y = r.top;
    return true;
  };
  const watched = typeof IntersectionObserver === 'function';
  let observer: IntersectionObserver | undefined;
  // while it moves, each frame; then only the observer's word (without one, each frame)
  const reading = frames(() => {
    if (!anchor.isConnected) return;
    if (read()) {
      still = 0;
      told.moved();
    } else still++;
    if (watched && still >= StillFrames) arm();
    else reading.request();
  });
  const chase = () => {
    observer?.disconnect();
    observer = undefined;
    still = 0;
    reading.request();
  };
  /** Watches the box it is in now: the first answer is that box as drawn, a later one says that it left it. */
  const arm = () => {
    const doc = anchor.ownerDocument;
    const { clientWidth: w, clientHeight: h } = doc.documentElement;
    const r = anchor.getBoundingClientRect();
    if (r.left !== x || r.top !== y) return chase();
    // none is drawn (hidden with its view): the resize says when it is back
    if (!r.width || !r.height) return;
    const inset = (px: number) => `${-Math.floor(px)}px`;
    let first = true;
    const answered = (entries: IntersectionObserverEntry[]) => {
      const now = entries[entries.length - 1].boundingClientRect;
      const moved = !first || Math.abs(now.left - x) >= 0.5 || Math.abs(now.top - y) >= 0.5;
      first = false;
      if (moved) chase();
    };
    const options = {
      rootMargin: `${inset(r.top)} ${inset(w - r.right)} ${inset(h - r.bottom)} ${inset(r.left)}`,
      threshold: Shares,
    };
    try {
      // a frame's own page: by default a page in a frame is measured in the page around it
      observer = new IntersectionObserver(answered, { ...options, root: doc });
    } catch {
      observer = new IntersectionObserver(answered, options);
    }
    observer.observe(anchor);
  };
  scope.onCleanup(() => observer?.disconnect());
  scope.onActive((active) => {
    if (active) chase();
    else {
      observer?.disconnect();
      observer = undefined;
    }
  });
  read();
}
