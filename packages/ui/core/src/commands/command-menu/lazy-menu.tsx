/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A command menu whose code loads when it is first opened (commands §5.8): until it is there a field that is not seen
// has the focus and takes what is typed (a press on a button that takes no focus, Safari's, left it in the field that
// had it: the line went there), and the menu starts with that text. It imports no menu.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, deepActiveElement, effect, getScope, onCleanup, Show } from '../../dom/index.js';
import type { LoadOnce } from '../../load-once.js';
import { state } from '../../state.js';

export interface LazyMenuProps<At, View> {
  /** Open: where; closed: none. */
  readonly opened: ReadonlyState<At | undefined>;
  readonly view: LoadOnce<View>;
  /** The field's name while the menu loads (the search box's). */
  readonly label: string;
  /** Closes it: Escape in the field, or the load failed (the next open tries again). */
  onClose(): void;
  /** The menu; `typed`: what was typed while it loaded, its `initial` text. */
  children(at: At, view: View, typed: string): Child;
}

export function LazyMenu<At extends object, View>(props: LazyMenuProps<At, View>) {
  const { opened, view } = props;
  // boxed: a view may be a function, a class
  const loaded = state<{ readonly view: View } | undefined>(
    view.value === undefined ? undefined : { view: view.value },
  );
  const shown = derive([opened, loaded], (at, v) => (at && v ? { at, view: v.view } : undefined));
  const waiting = derive([opened, loaded], (at, v) => !!at && !v);
  const scope = getScope()!;
  const field = (
    <input
      type="text"
      aria-label={props.label}
      aria-busy="true"
      autocomplete="off"
      data-msui-menu-loading=""
      style="position: absolute; opacity: 0; width: 1px; height: 1px; pointer-events: none;"
      onKeyDown={(e) => {
        // not an IME's: that ends its composition (commands §5.1)
        if (e.key === 'Escape' && !e.isComposing) props.onClose();
      }}
    />
  ) as HTMLInputElement;
  // what had the focus before the field took it
  let opener: HTMLElement | undefined;
  const giveBack = () => {
    const now = deepActiveElement();
    if ((!now || now === field) && opener?.isConnected) opener.focus({ preventScroll: true });
    opener = undefined;
  };
  effect(opened, (at) => {
    if (loaded.value) return;
    if (!at) return giveBack();
    opener = deepActiveElement();
    field.value = '';
    view.load().then(
      (v) => {
        if (scope.disposed) return;
        // the menu remembers what has the focus, to give it back as it closes; its box takes it in the same task, so no
        // key falls between
        giveBack();
        loaded.set({ view: v });
      },
      () => {
        if (!scope.disposed && opened.value) props.onClose();
      },
    );
  });
  // removed while it loads
  onCleanup(giveBack);
  // drawn by the watch below, a microtask after the open: it takes the focus once it is in the page
  const claim = (tries: number) => {
    if (!waiting.value) return;
    if (field.isConnected) field.focus({ preventScroll: true });
    else if (tries > 0) queueMicrotask(() => claim(tries - 1));
  };
  effect(waiting, (w) => w && queueMicrotask(() => claim(4)));
  return (
    <>
      <Show when={waiting}>{() => field}</Show>
      <Show when={shown}>
        {({ at, view }) => {
          const typed = field.value;
          field.value = '';
          return props.children(at, view, typed);
        }}
      </Show>
    </>
  );
}
