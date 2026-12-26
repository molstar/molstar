/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a viewer gives its canvas's and its band's menus (viewer › Selection › Menus): its run, its overrides, its
// places' rows, its legends and the clipboard.

import type { StructPlugin } from '@molstar/struct-plugin';
import { menuRows } from '../../menu-rows.js';
import type { StructViewer } from '../../viewer.js';
import { anyLegendShown } from '../looks/legends-shown.js';
import { asPerson } from '../run-options.js';
import type { StageMenuHost } from './stage-menus.js';

/** The clipboard, where the page has one. */
export const clipboardCopy = (): Pick<StageMenuHost, 'copy'> =>
  typeof navigator !== 'undefined' && navigator.clipboard
    ? {
        copy(text) {
          // what is on it stays, rather than nothing in its place
          if (text) void navigator.clipboard.writeText(text).catch(() => undefined);
        },
      }
    : {};

export const viewerMenuHost = (viewer: StructViewer): StageMenuHost => ({
  plugin: viewer.plugin,
  run: viewer.run,
  legends: anyLegendShown(viewer.plugin, viewer.spec.legends),
  rows: (place, on) => menuRows(viewer, place, on),
  pieces: viewer.places.pieces,
  ...clipboardCopy(),
});

/** What a canvas or a band with no viewer gives its menus: a row is a press on it. */
export const aloneMenuHost = (plugin: StructPlugin): StageMenuHost => ({
  plugin,
  run: asPerson(plugin),
  ...clipboardCopy(),
});
