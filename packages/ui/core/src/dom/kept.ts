/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child } from './jsx-types.js';
import { deepActiveElement } from './focus.js';
import { insert, renderIn } from './render.js';
import { type MaybeReactive, requireScope, toStream } from './scope.js';

/**
 * What a focusable ancestor is (the focus's place when a kept part hides with no `returnFocus` of its own, or when what a
 * floating part hung from is gone): what can hold
 * content; a button or a field never holds a focusable part.
 */
export const FocusableAncestor = 'a[href], [tabindex], [contenteditable="true"]';

/**
 * A part kept once built (dom §1): `children` is built the first time `when` holds, in a scope of its own, then only
 * shown and hidden, never built again. Shown, its box is `display: contents` (it adds no box: the content lays out as
 * its parent's child); hidden, `display: none`, and its scope paused (as `activity`: no binding listens, `onActive`
 * hooks told), so what lives in it (a scroll, a draft, a plot's zoom) is kept. A `when` that turns false while the
 * content is being built lets the build finish, then hides it. Disposed with the scope it was made in.
 *
 * Hidden with the focus inside, the focus goes to `returnFocus()` (dom §7: a removal says where the focus goes), else
 * to its nearest focusable ancestor.
 *
 * `Show` is for content that goes when it hides; `activity` for content that stays shown, only paused.
 */
export function Kept(props: {
  when: MaybeReactive<boolean>;
  children: () => Child;
  /** Where the focus goes when the part hides with the focus inside (default: its nearest focusable ancestor). */
  returnFocus?: () => HTMLElement | null | undefined;
}): HTMLElement {
  const owner = requireScope('Kept');
  const el = document.createElement('div');
  el.dataset.msuiKept = '';
  el.style.display = 'none';
  const scope = owner.child();
  let built = false;
  let building = false;
  let shown = false;
  let latest = false;
  const apply = (v: boolean) => {
    latest = v;
    // The scope first: a part hidden during its own build (a set in it) is made paused.
    scope.setActive(v);
    if (building) return;
    if (v && !built) {
      building = true;
      try {
        renderIn(scope, el, () => insert(el, props.children(), null));
      } finally {
        building = false;
        built = true;
      }
    }
    // What `when` is now (it may have turned false during the build).
    if (latest === shown) return;
    shown = latest;
    if (!shown && el.contains(deepActiveElement() ?? null))
      (props.returnFocus?.() ?? el.parentElement?.closest<HTMLElement>(FocusableAncestor))?.focus({
        preventScroll: true,
      });
    el.style.display = shown ? 'contents' : 'none';
  };
  const stream = toStream(props.when);
  // Not `bind`: the part keeps following `when` while an outer scope is paused (as `activity`'s flag does), so it is
  // shown or hidden as the outer one resumes, built only once.
  if (!stream) apply(!!props.when);
  else owner.add(stream.subscribe((v) => apply(!!v)));
  return el;
}
