/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a person opened, brought into the window (viewer › Hosts › Panels alone, Into view).

/** How long what is opened may grow (its code or its params arrive) and still be followed. */
const GrowMs = 1500;

/** Whether an app keeps `el` out of sight on purpose: not drawn, in a drawer moved out of its box, or fixed in place. */
function placedElsewhere(el: HTMLElement): boolean {
  if (typeof el.checkVisibility === 'function' && !el.checkVisibility({ visibilityProperty: true })) return true;
  const at = el.getBoundingClientRect();
  for (let e: Element | null = el; e && e !== document.body && e !== document.documentElement; e = parentOf(e)) {
    const { position, overflowX, overflowY } = getComputedStyle(e);
    if (position === 'fixed') return true;
    if (e === el) continue;
    const box = e.getBoundingClientRect();
    const hides = (o: string) => o === 'hidden' || o === 'clip';
    if (hides(overflowX) && (at.left >= box.right || at.right <= box.left) && at.width > 0) return true;
    if (hides(overflowY) && (at.top >= box.bottom || at.bottom <= box.top) && at.height > 0) return true;
  }
  return false;
}

const parentOf = (e: Element): Element | null =>
  e.parentElement ?? (e.getRootNode() as Partial<ShadowRoot>).host ?? null;

/** Whether as much of `el` shows as a window has room for: all of it, or half a window of one that is taller. */
function shows(el: HTMLElement): boolean {
  const { top, bottom, height } = el.getBoundingClientRect();
  return Math.min(bottom, innerHeight) - Math.max(top, 0) >= Math.min(height, innerHeight / 2) - 1;
}

function bring(el: HTMLElement): void {
  if (el.isConnected && !shows(el) && !placedElsewhere(el))
    el.scrollIntoView?.({ block: 'nearest', inline: 'nearest' });
}

/**
 * Brings `el` into view by the least scroll, a frame later (it is drawn), and again as it grows, until the person does
 * something else; returns what stops it. In view already, nothing moves.
 */
export function intoView(el: HTMLElement): () => void {
  let grows: ResizeObserver | undefined;
  let timer: ReturnType<typeof setTimeout> | undefined;
  const Acts = ['wheel', 'touchmove', 'pointerdown', 'keydown'] as const;
  const stop = () => {
    cancelAnimationFrame(frame);
    clearTimeout(timer);
    grows?.disconnect();
    for (const a of Acts) removeEventListener(a, stop, true);
  };
  const frame = requestAnimationFrame(() => {
    bring(el);
    if (typeof ResizeObserver === 'undefined') return;
    grows = new ResizeObserver(() => bring(el));
    grows.observe(el);
    for (const a of Acts) addEventListener(a, stop, { capture: true, passive: true });
    timer = setTimeout(stop, GrowMs);
  });
  return stop;
}
