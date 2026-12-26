/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** Four canvases on two pages; `file` a structure's address on the page's own server. */
export const start = (file = '../../../data/examples/1cbs_full.bcif') =>
  Promise.all([
    embed('light', file),
    embed('light-given', file, '#e3d3b4'),
    embed('dark', file),
    embed('dark-given', file, '#ffffff'),
  ]);
