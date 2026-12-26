/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree's chunk (viewer › State tree), loaded as it first shows: the app's start carries none of it. One that
// fails to load (a redeploy since the page opened, the network) says so with Retry (`LazyPart`), never an empty panel.

import { LoadOnce } from '@molstar/ui/load-once';

export const StateTreeCode = new LoadOnce(() => import('./state-tree-page.js'));

/** Loads the chunk (once; a test or a host may load it ahead). */
export const loadStateTreePage = () => StateTreeCode.load();
