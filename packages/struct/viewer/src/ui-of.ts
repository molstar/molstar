/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `ui` of a plugin (viewer › Hosts › Panels alone, One plugin, one ui), apart from what makes one: the viewer asks.

import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructUi } from './ui.js';

const Uis = new WeakMap<StructPlugin, StructUi>();

/** The `ui` there is on `plugin`: for the parts of a page that know only the plugin. None: `createStructUi` makes it. */
export const structUiOf = (plugin: StructPlugin): StructUi | undefined => Uis.get(plugin);

/** Holds `ui` as the plugin's; none: there is none any more. */
export const setUiOf = (plugin: StructPlugin, ui: StructUi | undefined): void =>
  void (ui ? Uis.set(plugin, ui) : Uis.delete(plugin));
