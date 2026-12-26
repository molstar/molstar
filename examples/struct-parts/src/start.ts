/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

export const start = async (file = '../../../data/examples/1cbs_full.bcif') => [
  await embed('viewer', file, document.querySelector<HTMLInputElement>('#notes')!),
];
