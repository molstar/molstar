/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry of a page that holds a script and shows none itself (command language › Scripts), measured by sizes.mjs.

import { pymol } from '@molstar/command-language-extension/scripts';

export const picture = pymol('fetch 1cbs; as cartoon');
