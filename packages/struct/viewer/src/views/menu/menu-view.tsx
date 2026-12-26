/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu over the stage (viewer › Command menu): `@molstar/ui`'s `CommandMenu`, drawn in the stage's
// overlays while the model says it is open, so it is centred over the stage wherever it was opened from. The menu's
// view is a chunk of its own, loaded at the first open (the app's start carries the model only; ui's `LazyMenu` keeps
// what is typed meanwhile).

import { derive } from '@molstar/core/reactive';
import { LazyMenu } from '@molstar/ui/commands/command-menu/lazy-menu';
import { LoadOnce } from '@molstar/ui/load-once';
import type { CommandMenu as CommandMenuView } from './command-menu.js';
import type { CommandMenuModel } from './menu-model.js';

/** The menu's view, loaded once (a failed load is tried again at the next open). */
export const CommandMenuCode = new LoadOnce<typeof CommandMenuView>(() =>
  import('./command-menu.js').then((m) => m.CommandMenu),
);

export const loadCommandMenu = () => CommandMenuCode.load();

export function CommandMenuLayer(props: {
  model: CommandMenuModel;
  /** The view (a test's own, to hold the chunk); the shared one by default. */
  view?: LoadOnce<typeof CommandMenuView>;
  /** Where the focus goes as it closes when what opened it is gone (the viewer's root; viewer › Command menu). */
  returnFocus?: () => HTMLElement | undefined;
}) {
  const { model } = props;
  return (
    <LazyMenu
      opened={model.opened}
      view={props.view ?? CommandMenuCode}
      label="Search commands"
      onClose={() => model.close()}
    >
      {(at, View, typed) => (
        // a preset's preview drawn: the menu steps aside (dimmed, `ViewerCss`), the structure under it shows
        <div data-struct-menu-layer="" data-previewing={derive(model.previewing, (p) => (p ? '' : undefined))}>
          <View
            manager={model.manager}
            onClose={() => model.close()}
            prefixes={model.prefixes}
            rowsOf={(text) => model.rowsOf(text)}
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
            {...(at.values ? { values: at.values } : {})}
            {...(typed || at.initial ? { initial: typed || at.initial } : {})}
            {...(at.direct ? { direct: true } : {})}
            {...(model.placement === 'anchored' && at.anchor ? { placement: 'anchored', anchor: at.anchor } : {})}
          />
        </div>
      )}
    </LazyMenu>
  );
}
