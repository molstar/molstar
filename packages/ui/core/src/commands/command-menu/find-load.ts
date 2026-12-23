/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find's answers (the search, its rows) load with the first menu that has find sources (commands §5.6): a menu of
// commands alone never pays for them. A bundler splits the chunk at this import; a host without one resolves a module.

import { LoadOnce } from '../../load-once.js';

export type FindModule = typeof import('./find-mode.js');

export const findLoader = new LoadOnce<FindModule>(() => import('./find-mode.js'));
