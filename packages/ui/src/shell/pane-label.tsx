/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import type { ContextMenuItem } from '../components/context-menu/context-menu.js';
import { openMenuBelow } from '../components/context-menu/context-menu.js';
import { Icon, type IconRef } from '../components/icon/icon.js';
import { onCleanup } from '../dom/index.js';
import { StageBlock, StageBlockWords } from '../stage/stage-block.js';
import type { ShellModel } from './shell-model.js';
import { menuRoot } from './view-helpers.js';
import { paneMenu } from './view-menu.js';

export interface PaneLabelProps {
  shell: ShellModel;
  /** The pane: `content` or a view's ref. */
  pane: string;
  /** What it shows, as an icon: its button's face. */
  icon: IconRef;
  /** The app's rows, first in its menu (what the pane shows, as choices); the shell's pane menu follows. */
  rows?: () => readonly ContextMenuItem[];
}

/**
 * A pane's label (shell §2.1, The pane's label), for the lead of the pane's stage: its title (`paneTitle`), a button
 * whose menu is the app's rows and the pane's menu, and a double click on the block beside the button to fill the area
 * with the pane and back (`toggleMaximize`). Drawn as the toolbar line's block.
 */
export function PaneLabel(props: PaneLabelProps) {
  const { shell, pane } = props;
  const t = shell.labels;
  const open = new State(false);
  let close: (() => void) | undefined;
  onCleanup(() => close?.());
  const title = shell.paneTitle(pane);
  const filled = derive(shell.maximized, (m) => m === pane);
  const rows = (): ContextMenuItem[] => {
    const own = props.rows?.() ?? [];
    const shells = paneMenu(shell, pane);
    // the pane's own menu has no row for the content: its Maximize is the label's
    const panes: readonly ContextMenuItem[] =
      shells.length > 0 || pane !== 'content'
        ? shells
        : [
            filled.value
              ? {
                  id: 'restore',
                  label: t.showEveryPane,
                  icon: 'minimize-2' as const,
                  run: () => shell.toggleMaximize(pane),
                }
              : {
                  id: 'maximize',
                  label: t.maximize,
                  icon: 'maximize-2' as const,
                  run: () => shell.toggleMaximize(pane),
                },
          ];
    return [...own, ...panes.map((r, i) => (i === 0 && own.length ? { ...r, separated: true } : r))];
  };
  return (
    <StageBlock
      aria-label={title}
      data-tip={derive(filled, (f) => (f ? t.showEveryPane : t.maximizePaneTitle))}
      // beside the button: on it the first click opens the menu, whose row is the keyboard's path
      onDblClick={(e: MouseEvent) => {
        if (!(e.target as Element).closest('button')) shell.toggleMaximize(pane);
      }}
    >
      <span
        style="display: contents;"
        ref={(el: HTMLElement) => {
          const button = el.firstElementChild as HTMLElement;
          button.setAttribute('aria-haspopup', 'menu');
          button.setAttribute('aria-expanded', 'false');
        }}
      >
        <Button
          variant="ghost"
          icon={<Icon name={props.icon} />}
          title={t.paneOptions}
          aria-expanded={open}
          onClick={(e: MouseEvent) => {
            if (close) return close();
            const at = e.currentTarget as HTMLElement;
            open.set(true);
            close = openMenuBelow(menuRoot(at), at, rows(), () => {
              close = undefined;
              open.set(false);
            });
          }}
        />
      </span>
      <StageBlockWords>{title}</StageBlockWords>
    </StageBlock>
  );
}
