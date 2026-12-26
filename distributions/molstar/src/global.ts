/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plain script (`build/view/molstar-view.global.js`): the module's names as the global `molstar`.

import { setImportWords } from '@molstar/struct-plugin';
import { scriptWords } from './import-words.js';
import { joinGlobal } from './join-global.js';
import * as names from './start.js';

const { src } = (document.currentScript as HTMLScriptElement | null) ?? {};
setImportWords(scriptWords, src?.replace(/[^/]*$/, 'molstar-view.d.ts'));
joinGlobal({ ...names });
