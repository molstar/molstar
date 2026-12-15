/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { bind, eventTarget, on, requireScope, setAttr } from '../dom/index.js';
import { pressGuard } from './press-guard.js';
import type { StageModel } from './stage-model.js';

// The idle chrome's view (stage §2, Idle): what tells the model that something happened over the stage, what keeps
// it awake as the wait ends, and the touch that ends idle doing only that.

/** An item of the chrome that stays while it is idle (a caption): `data-msui-stage-stays`. */
export const StaysAttribute = 'data-msui-stage-stays';
/** What keeps the chrome awake while it is shown (a notice with an action): `data-msui-stage-awake`. */
export const AwakeAttribute = 'data-msui-stage-awake';

/**
 * Follows `root` (the stage) for its model's idle: a pointer move, a press, a key or a focus over it ends idle and
 * starts the wait over; its `data-idle` the styles fade the chrome by. Listeners attached once, in the current scope;
 * a move writes a flag (the model's), nothing else.
 */
export function idleChrome(root: HTMLElement, ink: HTMLElement, model: StageModel): void {
  requireScope('idleChrome');
  const doc = root.ownerDocument;
  const win: EventTarget = doc.defaultView ?? doc;
  const wake = () => model.activity();
  let pressed = false;
  let onChrome = false;
  bind(model.idle, (i) => setAttr(root, 'data-idle', i));

  // what keeps it awake, asked as the wait ends
  model.setAwake(
    () =>
      pressed ||
      onChrome ||
      !!ink.querySelector(`[${AwakeAttribute}], [aria-haspopup][aria-expanded="true"], :focus-visible`),
  );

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
  on<PointerEvent>(
    root,
    'pointermove',
    (e) => {
      onChrome = e.pointerType === 'mouse' && ink.contains(eventTarget(e) as Node);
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
      const at = eventTarget(e);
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
    requireScope('idleChrome').onCleanup(() => notices.disconnect());
  }
  // never under reduced motion, followed as it changes
  const query = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
  if (query) {
    model.setReducedMotion(!!query.matches);
    if (typeof query.addEventListener === 'function')
      on(query, 'change', () => model.setReducedMotion(!!query.matches));
  }
}
