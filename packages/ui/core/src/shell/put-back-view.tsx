/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { openMenu } from '../components/context-menu/context-menu.js';
import { Icon } from '../components/icon/icon.js';
import { Show } from '../dom/index.js';
import { railGroup } from './layout.js';
import type { ShellModel } from './shell-model.js';
import { frameShows } from './view-helpers.js';
import { putBackRows } from './view-menu.js';

/**
 * Whether the Put back button is needed (shell §3.1, §3.2): a hidden view is to put back (not an on-demand one) and no
 * frame shows whose ⋯ could do it (every frame's ⋯ ends with Put back ›).
 */
export function putBackShown(shell: ShellModel): ReadonlyState<boolean> {
  return derive(
    [shell.layout, shell.views, shell.absent],
    (l) => l.hidden.length > 0 && putBackRows(shell, l.hidden).length > 0 && !frameShows(shell, l),
  );
}

/**
 * Put back in the main area's corner (shell §3.2) where no rail is drawn (no such part, no rail column, or the rail
 * hidden): every hidden view is then still in the pointer's reach. Not in compact (its sheet's bar).
 */
export function PutBack(props: { shell: ShellModel }) {
  const { shell } = props;
  const back = putBackShown(shell);
  const rail = shell.hasPart('rail');
  const shown = derive(
    [back, shell.layout, shell.mode, shell.expanded],
    (b, l, m, e) => b && m !== 'compact' && !e && !(rail && railGroup(l) && l.rail),
  );
  return (
    <Show when={shown}>
      {() => (
        <Button
          variant="ghost"
          icon={<Icon name="eye" />}
          title={shell.labels.putBackMenu}
          data-put-back=""
          aria-haspopup="menu"
          onClick={(ev: MouseEvent) => {
            const anchor = ev.currentTarget as Element;
            openMenu({ below: anchor }, putBackRows(shell, shell.layout.value.hidden));
          }}
        />
      )}
    </Show>
  );
}
