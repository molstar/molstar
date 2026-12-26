/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { Here, testWeb } from '@molstar/mvs-stories/testing';

export { Gone, Here, story, testStoryPlugin } from '@molstar/mvs-stories/testing';

const Structure = readFileSync(resolve(process.cwd(), 'data/examples/1cbs_full.bcif'));

/** A web with one structure's file, and what is put `at` an address. */
export const web = (at: Record<string, string> = {}, answers?: () => Promise<void>) =>
  testWeb({ [Here]: Structure, ...at }, answers);
