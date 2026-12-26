/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `molstar`: Mol* in a web page. It only composes: what the packages export, and nothing of its own but how a page
// that has no package manager gets at the rest (`features`, `panels`).

import { setImportWords } from '@molstar/struct-plugin';
import { moduleWords } from './import-words.js';

export * from './start.js';

/**
 * The viewer's panels and controls in a page's own elements: `(await panels()).createStructUi(await view.plugin)`.
 * Not in the plain script, which would carry their 340 kB to every page.
 */
export const panels = () => import('@molstar/struct-viewer/ui');

// A page has these by the address of one file: "import … from '@molstar/…'" is of no use to it.
// (of npm there is a package manager, which has the types)
const at = /^(.*\/build\/view\/)/.exec(import.meta.url)?.[1];
setImportWords(moduleWords, at && `${at}molstar-view.d.ts`);
