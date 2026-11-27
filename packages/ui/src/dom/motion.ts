/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Motion is the application's (dom §5): `Show`'s `reveal` marks opening content with `data-reveal` (its style animates
// it) and asks `Motion.close` to play a closing back; `swap` asks `Motion.swap` to run a replacement as a transition.
// Unset, content closes at once and a swap is a plain update. A reveal plays once (`markReveal`): its mark goes when its
// animation ends, so content shown again (a kept view put back, a tab shown, an ancestor out of `display: none`) does not
// replay it (dom §5).

export type RevealKind = 'grow' | 'side' | 'fade';

export const Motion: {
  /** Plays `el` closing; undefined when nothing plays (reduced motion, no support): it goes at once. */
  close?(el: Element, kind: RevealKind): Animation | undefined;
  /** Runs `update` as a transition scoped to `scope`, where the platform has them; else runs it now. */
  swap?(scope: Element | null | undefined, update: () => void): void;
} = {};

export function playClose(el: Element, kind: RevealKind): Animation | undefined {
  return Motion.close?.(el, kind);
}

export function swapIn(scope: Element | null | undefined, update: () => void): void {
  if (Motion.swap) Motion.swap(scope, update);
  else update();
}

/** Each marked element's cleanup: one reveal at a time, a new one detaches the last (its handlers, its frame). */
const Reveals = new WeakMap<Element, () => void>();

/** The attribute of a reveal kind: a fold's grow is the bare mark. */
const markOf = (kind: RevealKind) => (kind === 'grow' ? '' : kind);

/**
 * Marks `el` to be revealed (`data-reveal`, `''` for a grow, `'side'` or `'fade'`: the application's style animates it)
 * once: the mark goes when its own animation ends, or on the next frame when none runs (none started, or it was cancelled: reduced
 * motion, `animation: none`, hidden mid-way, no layout), so a later re-show (a CSS animation restarts when its element leaves
 * `display: none` or is put back in the document) never plays it again. Marked again while revealing, the reveal
 * restarts with one handler: the last one's are detached first (dom §5).
 */
export function markReveal(el: Element, kind: RevealKind): void {
  Reveals.get(el)?.();
  if (el.hasAttribute('data-reveal')) {
    el.removeAttribute('data-reveal');
    // a restart: the style reads the element unmarked once, so the animation begins again
    void (el as HTMLElement).offsetWidth;
  }
  let frame: number | ReturnType<typeof setTimeout> | undefined;
  const cleanup = () => {
    el.removeEventListener('animationend', done);
    el.removeEventListener('animationcancel', done);
    if (frame !== undefined)
      (typeof cancelAnimationFrame === 'function' ? cancelAnimationFrame : clearTimeout)(frame as never);
    if (Reveals.get(el) === cleanup) Reveals.delete(el);
  };
  const clear = () => {
    cleanup();
    el.removeAttribute('data-reveal');
  };
  // an end is the reveal's; a cancel may be the last reveal's, delivered after a restart: the mark goes only if nothing
  // runs on the element by the next frame (hidden mid-way: it goes; restarted: the new one runs on)
  function done(e: Event) {
    if (e.target !== el) return;
    if (e.type === 'animationend') clear();
    else later();
  }
  el.addEventListener('animationend', done);
  el.addEventListener('animationcancel', done);
  el.setAttribute('data-reveal', markOf(kind));
  Reveals.set(el, cleanup);
  // none running by the next frame (or nothing can tell): nothing will end it, so the mark goes now
  const check = () => {
    frame = undefined;
    const running = typeof el.getAnimations === 'function' ? el.getAnimations().length > 0 : false;
    if (!running) clear();
  };
  function later() {
    if (frame !== undefined) return;
    frame = typeof requestAnimationFrame === 'function' ? requestAnimationFrame(check) : setTimeout(check, 16);
  }
  later();
}
