/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The context menu with the set of icons (styles §4.1): an app's rows name any, drawn as the menu opens. What a small page
// takes alone (a tree) opens its menus by `open-menu.tsx`, without the set.
import '../icon/set.js';
import type { MenuItem } from './menu-level.js';
import { type MenuAt, type MenuClose, type MenuOptions, openMenu as open } from './open-menu.js';

export {
  AimStopMs,
  aimsAt,
  type MenuItem,
  type MenuPicture,
  type MenuLevelOptions,
  type MenuLevels,
  menuLevels,
  submenuRows,
  type MenuBy,
  type MenuAt,
  type MenuClose,
  type MenuOptions,
  DragSlopPx,
  menuPressActive,
  installMenuPress,
} from './open-menu.js';

/** `openMenu` (`open-menu.tsx`), any icon of its rows drawn at once. A function of its own: a bundler skips a re-export. */
export function openMenu(at: MenuAt, items: readonly MenuItem[], options?: MenuOptions): MenuClose {
  return open(at, items, options);
}
