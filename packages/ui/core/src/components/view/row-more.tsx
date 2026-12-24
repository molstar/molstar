/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { type MaybeReactive, Show } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { type MenuAt, menuPressActive } from '../context-menu/open-menu.js';
import { openRouteMenu } from '../context-menu/menu-routes.js';
import type { ContextMenus } from '../context-menu/routes.js';
import { Glyph } from '../icon/glyph.js';
import { lucideEllipsis } from '../icon/_generated/lucide/ellipsis.js';
import { inSameRow } from '../tree/same-row.js';
import { classes } from './_generated/row.module.css.js';

/**
 * A row's "…" (styles §10, the row menu): a ghost button that opens the row's menu (`aria-haspopup="menu"`: it opens on
 * the press, `installMenuPress`), its press never picking the row. `when` false (a row with no menu now): an empty slot
 * of its width in its place, so the controls before it (the eye) keep one column on every row of a list. The menu is
 * the one a right-click on the row opens: `menu`, the target's route (context-menu §3) under the button; else `open`,
 * given the button and where its menu goes: under it, and under the same row's where a tree made the row again as its
 * node changed (tree §1), so the menu stays.
 */
export function RowMore<T>(props: {
  label: MaybeReactive<string>;
  open?: (anchor: HTMLElement, at: MenuAt) => void;
  menu?: { readonly menus: ContextMenus<T>; readonly target: T };
  when?: ReadonlyState<boolean>;
}) {
  const open = (anchor: HTMLElement, e: MouseEvent) => {
    const menu = props.menu;
    if (!menu) return props.open?.(anchor, { below: inSameRow(anchor, '[data-row-more] button') });
    // a key's click rings the first row; a press's (its click run at once, `installMenuPress`) is the pointer's
    const keyboard = e.detail === 0 && !menuPressActive();
    openRouteMenu(menu.menus, menu.target, { below: inSameRow(anchor, '[data-row-more] button') }, { keyboard });
  };
  const button = () => {
    const el = (
      <Button
        variant="ghost"
        size="xs"
        title={props.label}
        icon={<Glyph glyph={lucideEllipsis} />}
        onClick={(e: MouseEvent) => {
          e.stopPropagation();
          open(e.currentTarget as HTMLElement, e);
        }}
      />
    ) as HTMLElement;
    el.setAttribute('aria-haspopup', 'menu');
    return el;
  };
  return (
    <span class={classes.more} data-row-more="">
      {props.when ? <Show when={props.when}>{button}</Show> : button()}
    </span>
  );
}
