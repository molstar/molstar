/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setAttr } from '../../dom/index.js';
import { EscapeClaim } from '../popover/dismiss.js';

/**
 * What is typed in a field and not applied yet is a draft, and a draft owns Escape (field §2): the text that holds comes
 * back, the focus stays, and nothing else hears the key (`EscapeClaim`: an overlay or the app's ladder waits for the
 * next one). `held` is the text of the value that holds. The listeners are the field's own, not delegated, so none
 * between it and the document takes the same Escape; they go with the element.
 */
export function escapeDraft(
  el: HTMLInputElement | HTMLTextAreaElement,
  held: () => string,
  restored?: () => void,
): { claim(): void } {
  const claim = () => setAttr(el, EscapeClaim, el.value !== held() ? 'own' : false);
  el.addEventListener('input', claim);
  el.addEventListener('keydown', ((e: KeyboardEvent) => {
    // a key that ends an IME composition is the composition's
    if (e.key !== 'Escape' || e.isComposing || el.value === held()) return;
    el.value = held();
    claim();
    restored?.();
    e.preventDefault();
    e.stopPropagation();
  }) as EventListener);
  return { claim };
}
