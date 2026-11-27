/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu over the stage (viewer › Command menu): `@molstar/ui`'s `CommandMenu`, drawn in the stage's
// overlays while the model says it is open, so it is centred over the stage wherever it was opened from. The menu's
// view is a chunk of its own, loaded at the first open (the app's start carries the model only).

import { derive, State } from '@molstar/core/reactive';
import type { CommandMenu as CommandMenuView } from '@molstar/ui/components/command-menu/command-menu';
import { effect, Show } from '@molstar/ui/dom';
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

export function CommandMenuLayer(props: { model: CommandMenuModel }) {
  const { model } = props;
  const loaded = new State(view);
  const shown = derive([model.opened, loaded], (at, v) => (at && v ? { at, View: v } : undefined));
  effect(model.opened, (at) => {
    if (at && !loaded.value)
      void loadCommandMenu().then(
        (v) => loaded.set(v),
        () => model.close(),
      );
  });
  return (
    <Show when={shown}>
      {({ at, View }) => {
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
              {...(at.group !== undefined ? { group: at.group } : {})}
              {...(at.initial ? { initial: at.initial } : {})}
              {...(at.direct ? { direct: true } : {})}
              {...(model.placement === 'anchored' && at.anchor ? { placement: 'anchored', anchor: at.anchor } : {})}
            />
          </div>
        );
      }}
    </Show>
  );
}
