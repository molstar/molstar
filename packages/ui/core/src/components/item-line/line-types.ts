/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Items } from '../../contribution-list.js';
import type { Child } from '../../dom/index.js';
import type { ActionSource, Live } from '../action/action.js';
import type { MenuItem } from '../context-menu/menu-level.js';
import type { IconRef } from '../icon/icon.js';
import type { ToolbarItem } from '../toolbar/toolbar.js';
import type { LineForm, LineSizes } from './line-fit.js';

// The types of a line of items (item-line §1): an item is an action, or content of the app's own; where it stands, its
// forms and when it yields are told by the item.

/** Where an item stands on the line, and how it yields. */
export interface LinePlace {
  readonly id: string;
  /** The block it is in (`ItemLineProps.blocks`); items of one block share a surface. None: the line's plain block. */
  readonly block?: string;
  /** Its group in the block: a separator between groups, and in a menu a section under the group's label. */
  readonly group?: { readonly id: string; readonly label?: string };
  /** Higher yields later (default 0); ties go to the later item. */
  readonly priority?: number;
  /**
   * Its forms, widest first (default: an action's `full`, `icon`, `menu`; content's `full`, and `menu` when it has a
   * `row`). Without `menu` it never leaves the line.
   */
  readonly forms?: readonly LineForm[];
  /** Kept on a compact line, in its last form that is no menu's; `on`: so while it is on and another item is kept. */
  readonly keep?: boolean | 'on';
  /** Below this free width (px) it is in its menu whatever room there is. */
  readonly menuBelow?: number;
  /** Items of one name, side by side in a block, change their form together (a set of tools); the first one's place counts. */
  readonly together?: string;
}

/** An action on the line: a toolbar's button (its caption while `full`), a row in a menu. */
export type LineAction = ToolbarItem &
  LinePlace & {
    /** One of a set of which one is on: a radio row in a menu, and the line's menu wears its icon while it is on. */
    readonly choice?: boolean;
    readonly view?: undefined;
    readonly row?: undefined;
  };

/** Content of the app's own on the line (a field, a selection's summary), and its row in a menu. */
export interface LineContent extends LinePlace {
  /** What is drawn, in the form it has (`menu` while it is not on the line). None: it is only ever a row. */
  view?(form: ReadonlyState<LineForm>): Child;
  /** Its row, made as the menu opens. */
  row?(): MenuItem;
  /** Its width (px), so the fit never measures it; without it (and `measure`), what is drawn is measured as it resizes. */
  readonly width?: Live<number>;
  /** Its forms' widths, for content that measures its own words: `at` is the line, once it is in the page. */
  measure?(at: ReadonlyState<Element | undefined>): ReadonlyState<readonly number[]>;
  /** While true it takes the room the others leave, from its least width. */
  readonly stretch?: ReadonlyState<boolean>;
  /** It draws its own surface: its block has none. */
  readonly bare?: boolean;
  readonly visible?: Live<boolean>;
}

export type LineItem = LineAction | LineContent;

/** The button of a menu that holds what the line does not show. */
export interface LineMenuFace {
  readonly icon?: IconRef;
  /** Its name; given how many it holds. */
  readonly label?: string | ((n: number) => string);
  /** Words beside its icon. */
  readonly caption?: string;
}

/** A surface on the line. */
export interface LineBlock {
  readonly id: string;
  /** Its accessible name. */
  readonly label?: string;
  /** Its own menu, at its end, for its items that yielded; none: they are in the line's. */
  readonly menu?: LineMenuFace;
  /** On a compact line that keeps items, its menu holds the rest of the line. */
  readonly rest?: boolean;
  /** It stands at the line's end. */
  readonly end?: boolean;
}

/** The line's own text (English by default, `DefaultItemLineLabels`). */
export interface ItemLineLabels {
  /** A menu's name when its face has none. */
  more(n: number): string;
}

export const DefaultItemLineLabels: ItemLineLabels = {
  more: (n) => (n === 1 ? '1 more' : `${n} more`),
};

export interface ItemLineProps {
  /** Reads the buttons and rows that name a command (action §2). */
  source?: ActionSource;
  /** What is on the line, in its order: a list, a reactive list, or the modules' (`Contributions`). */
  items: Items<LineItem>;
  /** The blocks that need more than their name, in the line's order; a block not named here comes after them. */
  blocks?: readonly LineBlock[];
  /** The line's own menu, for the items whose block has none: its button, and where it stands (default the `end`). */
  menu?: LineMenuFace & { readonly at?: 'start' | 'end' };
  /** Whether the line is compact (a stage's `compact`): the items kept, the rest in one menu. */
  compact?: ReadonlyState<boolean>;
  /** The width it may take, its edges too (px), when the app knows it; default measured from the line once a resize. */
  width?: ReadonlyState<number>;
  /** Its blocks without a surface (a view's head). */
  flat?: boolean;
  /** Its sizes where they are not a stage's (`DefaultLineSizes`). */
  sizes?: Partial<LineSizes>;
  labels?: Partial<ItemLineLabels>;
}
