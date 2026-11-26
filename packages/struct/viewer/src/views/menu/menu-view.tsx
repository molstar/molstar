/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu over the stage (viewer › Command menu): `@molstar/ui`'s `CommandMenu`, drawn in the stage's
// overlays while the model says it is open, so it is centred over the stage wherever it was opened from.

import { CommandMenu } from '@molstar/ui/components/command-menu/command-menu';
import { Show } from '@molstar/ui/dom';
import type { CommandMenuModel } from './menu-model.js';

export function CommandMenuLayer(props: { model: CommandMenuModel }) {
  const { model } = props;
  return (
    <Show when={model.opened}>
      {(at) => (
        <CommandMenu
          manager={model.manager}
          onClose={() => model.close()}
          prefixes={model.prefixes}
          forms={model.forms()}
          openIn={(c) => model.placeOf(c)}
          {...(at.group !== undefined ? { group: at.group } : {})}
          {...(at.initial ? { initial: at.initial } : {})}
          {...(at.direct ? { direct: true } : {})}
          {...(model.placement === 'anchored' && at.anchor ? { placement: 'anchored', anchor: at.anchor } : {})}
        />
      )}
    </Show>
  );
}
