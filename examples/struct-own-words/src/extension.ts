/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructExtension } from '@molstar/struct-plugin';
import { Words } from './words.js';

/** The same words as an extension, for a viewer or a plugin made with it. */
export const Notebook: StructExtension = { id: 'notebook', title: 'Lab notebook', words: Words };
