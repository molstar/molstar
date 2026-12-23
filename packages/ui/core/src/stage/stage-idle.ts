/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  bind,
  effect,
  eventTarget,
  on,
  onCleanup,
  requireScope,
  runInScope,
  setAttr,
  type MaybeReactive,
  type ViewScope,
} from '../dom/index.js';
import { pressGuard } from './press-guard.js';
import type { StageModel } from './stage-model.js';

// The idle chrome's view (stage §2, Idle): what tells the model that something happened over the stage, what keeps
// it awake as the wait ends, and the touch that ends idle doing only that.

/** An item of the chrome that stays while it is idle (a caption): `data-msui-stage-stays`. */
export const StaysAttribute = 'data-msui-stage-stays';
/** Keeps an item of the chrome while it is idle: what is read, not worked (a caption's card, its `ref`). In a scope. */
export function staysWhileIdle(el: HTMLElement, stays: MaybeReactive<boolean> = true): void {
  bind(stays, (s) => setAttr(el, StaysAttribute, s));
}
/** What keeps the chrome awake while it is shown (a notice with an action): `data-msui-stage-awake`. */
export const AwakeAttribute = 'data-msui-stage-awake';

/**
 * Follows `root` (the stage) for its model's idle: its `data-idle` the styles fade the chrome by, and, only while the
 * app lets it idle (`mayIdle`), what ends idle or keeps it awake: a pointer move, a press, a key or a focus over it
 * ends idle and starts the wait over. Off, nothing listens; on, a move reads its event and writes a flag, nothing more.
 */
export function idleChrome(root: HTMLElement, ink: HTMLElement, model: StageModel): void {
  const owner = requireScope('idleChrome');
  bind(model.idle, (i) => setAttr(root, 'data-idle', i));
  let wired: ViewScope | undefined;
  const unwire = () => {
    wired?.dispose();
    wired = undefined;
  };
  effect(model.mayIdle, (may) => {
    unwire();
    if (!may) return;
    wired = owner.child();
    runInScope(wired, () => wire(root, ink, model));
  });
  onCleanup(unwire);
}

/** What idle listens to while the app lets it, in the current scope; its end takes it all back. */
function wire(root: HTMLElement, ink: HTMLElement, model: StageModel): void {
  const doc = root.ownerDocument;
  const win: EventTarget = doc.defaultView ?? doc;
  const wake = () => model.activity();
  let pressed = false;
  let onChrome = false;

  // What keeps it awake, asked as the wait ends. A menu open anywhere in the stage's document (or shadow root): one
  // opened from the canvas too (a right click), which lies outside the chrome.
  const menus = root.getRootNode() as ParentNode;
  model.setAwake(
    () =>
      pressed ||
      onChrome ||
      !!ink.querySelector(`[${AwakeAttribute}], :focus-visible`) ||
      !!menus.querySelector('[role="menu"]'),
  );
  onCleanup(() => model.setAwake(undefined));

  // A touch while idle ends it, and does only that: its press reaches nothing under it (a staying item was seen)
  const guard = pressGuard(root);
  on<PointerEvent>(
    root,
    'pointerdown',
    (e) => {
      pressed = true;
      const was = model.idle.value;
      wake();
      if (!was || e.pointerType === 'mouse') return;
      const at = eventTarget(e);
      if (at instanceof Element && at.closest(`[${StaysAttribute}]`)) return;
      guard.keep(e.pointerId);
      e.preventDefault();
      e.stopPropagation();
    },
    { capture: true },
  );
  for (const type of ['pointerup', 'pointercancel'])
    on(
      win,
      type,
      () => {
        pressed = false;
      },
      { capture: true },
    );
  // the target as dispatched (no `composedPath`: an array a move); retargeted out of a shadow tree, still in the chrome
  on<PointerEvent>(
    root,
    'pointermove',
    (e) => {
      onChrome = e.pointerType === 'mouse' && ink.contains(e.target as Node | null);
      wake();
    },
    { capture: true, passive: true },
  );
  on(root, 'pointerleave', () => {
    onChrome = false;
  });
  on(root, 'focusin', wake, { capture: true });
  // a key with the focus in the stage, or on nothing (the page's body)
  on<KeyboardEvent>(
    win,
    'keydown',
    (e) => {
      const at = e.target;
      if (at === doc.body || at === doc.documentElement || (at instanceof Node && root.contains(at))) wake();
    },
    { capture: true },
  );
  // a notice with an action comes while idle: shown
  if (typeof MutationObserver !== 'undefined') {
    const notices = new MutationObserver(() => {
      if (model.idle.value && ink.querySelector(`[${AwakeAttribute}]`)) wake();
    });
    notices.observe(ink, { childList: true, subtree: true, attributeFilter: [AwakeAttribute] });
    onCleanup(() => notices.disconnect());
  }
  // never under reduced motion, followed as it changes
  const query = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
  if (query) {
    model.setReducedMotion(!!query.matches);
    if (typeof query.addEventListener === 'function')
      on(query, 'change', () => model.setReducedMotion(!!query.matches));
  }
}
