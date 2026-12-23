/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The whole set of icons, 23 kB (styles §4.1): imported, every name draws on the first frame. `Icon` brings it, so what
// draws with it (the shell, a toolbar) does; a page of small parts whose names are many imports it once.

import { LucideIcons } from './_generated/lucide.js';
import { provideIconSet } from './icon-on-demand.js';

provideIconSet(LucideIcons);
