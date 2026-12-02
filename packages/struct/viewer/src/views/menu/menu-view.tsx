/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu over the stage (viewer › Command menu): `@molstar/ui`'s `CommandMenu`, drawn in the stage's
// overlays while the model says it is open, so it is centred over the stage wherever it was opened from. The menu's
// view is a chunk of its own, loaded at the first open (the app's start carries the model only). While it loads, a
// stand-in field holds the focus and what is typed (a press on a button that takes no focus, Safari's, left it in the
// field that had it: the line went there); the menu starts with that text, and closing gives the focus back to what
// had it before.

import { derive, State } from '@molstar/core/reactive';
import type { CommandMenu as CommandMenuView } from '@molstar/ui/components/command-menu/command-menu';
import { deepActiveElement, effect, Show } from '@molstar/ui/dom';
import type { CommandMenuModel } from './menu-model.js';

let view: typeof CommandMenuView | undefined;
let loading: Promise<typeof CommandMenuView> | undefined;

/** The menu's view, loaded once (a failed load is tried again at the next open). */
export function loadCommandMenu(): Promise<typeof CommandMenuView> {
  return (loading ??= import('@molstar/ui/components/command-menu/command-menu').then(
    (m) => (view = m.CommandMenu),
    (e: unknown) => {
      loading = undefined;
      throw e;
    },
  ));
}

export function CommandMenuLayer(props: {
  model: CommandMenuModel;
  /** The view's loader (a test's own, to hold the chunk); the shared one by default. */
  load?: () => Promise<typeof CommandMenuView>;
  /** Where the focus goes as it closes when what opened it is gone (the viewer's root; viewer › Command menu). */
  returnFocus?: () => HTMLElement | undefined;
}) {
  const { model } = props;
  const load = props.load ?? loadCommandMenu;
  const loaded = new State(props.load ? undefined : view);
  const shown = derive([model.opened, loaded], (at, v) => (at && v ? { at, View: v } : undefined));
  const waiting = derive([model.opened, loaded], (at, v) => !!at && !v);
  // the stand-in while the chunk loads, and what had the focus before it took it
  let opener: HTMLElement | undefined;
  const standIn = standInField(() => model.close());
  effect(model.opened, (at) => {
    // closed before the view came: the focus back where it was
    if (!at && !loaded.value && opener) {
      const now = deepActiveElement();
      if ((!now || now === standIn) && opener.isConnected) opener.focus({ preventScroll: true });
      opener = undefined;
    }
    if (!at || loaded.value) return;
    opener = deepActiveElement();
    standIn.value = '';
    void load().then(
      (v) => {
        // the focus back where it was (the menu remembers it, to give it back as it closes); the menu's field takes it
        // in the same task, so no key falls between
        if (deepActiveElement() === standIn && opener?.isConnected) opener.focus({ preventScroll: true });
        loaded.set(v);
      },
      () => model.close(),
    );
  });
  // drawn by the watch below (a microtask after the open): it takes the focus once it is in the page
  const claim = (tries: number) => {
    if (!waiting.value) return;
    if (standIn.isConnected) standIn.focus({ preventScroll: true });
    else if (tries > 0) queueMicrotask(() => claim(tries - 1));
  };
  effect(waiting, (w) => {
    if (w) queueMicrotask(() => claim(4));
  });
  return (
    <>
      <Show when={waiting}>{() => standIn}</Show>
      <Show when={shown}>
        {({ at, View }) => {
          const typed = standIn.value;
          standIn.value = '';
          // a preset's preview drawn: the menu steps aside (dimmed, `ViewerCss`), the structure under it shows
          return (
            <div data-struct-menu-layer="" data-previewing={derive(model.previewing, (p) => (p ? '' : undefined))}>
              <View
                manager={model.manager}
                onClose={() => model.close()}
                prefixes={model.prefixes}
                forms={model.forms()}
                openIn={(c) => model.placeOf(c)}
                // centred on the stage's own rect, its narrow rule (viewer › Command menu): the scrim fills the stage's
                // overlays, so its rect is the stage's
                within={(scrim) => scrim}
                narrowBelow={model.narrowBelow}
                // the canvas behind stays usable (a drag turns it); the viewer closes the menu on a press outside it
                passThrough
                // the opener gone (a run removed it): the viewer's root, so its keys (the menu's own) still reach it
                {...(props.returnFocus ? { returnFocus: props.returnFocus } : {})}
                {...(at.group !== undefined ? { group: at.group } : {})}
                {...(typed || at.initial ? { initial: typed || at.initial } : {})}
                {...(at.direct ? { direct: true } : {})}
                {...(model.placement === 'anchored' && at.anchor ? { placement: 'anchored', anchor: at.anchor } : {})}
              />
            </div>
          );
        }}
      </Show>
    </>
  );
}

/** The field that holds the focus and what is typed while the menu's chunk loads (hidden; Escape closes the menu). */
function standInField(close: () => void): HTMLInputElement {
  const attrs = {
    type: 'text',
    'aria-label': 'Search commands',
    'aria-busy': 'true',
    autocomplete: 'off' as const,
    'data-struct-menu-standin': '',
    style: 'position: absolute; opacity: 0; width: 1px; height: 1px; pointer-events: none;',
    onKeyDown: (e: Event) => {
      if ((e as KeyboardEvent).key === 'Escape') close();
    },
  };
  // visual-language-ignore: a hidden focus stand-in while the chunk loads; the menu's own field is the control
  return (<input {...attrs} />) as HTMLInputElement;
}
