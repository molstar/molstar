/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** The viewer in the page, and one in an element with no height: the console says so. */
export const start = (file = '../../../data/examples/1cbs_full.bcif') =>
  Promise.all([embed('viewer', file), embed('no-height', file)]);
