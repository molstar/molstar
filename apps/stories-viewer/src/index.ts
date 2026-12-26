/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/stories-viewer-app`: the page. What it shows is `app.tsx`'s; this only finds the element.

import './index.html';
import './favicon.ico';
import './favicon.svg';
import './images/example-kinase.jpg';
import './images/example-tata.jpg';
import './images/example-motm1.jpg';
import './images/example-animation.jpg';
import './images/example-audio.jpg';
import './images/example-molql.jpg';
import { startApp } from './app.js';

// when the app's code is in and evaluated: what `packages/struct/_measure/load.mjs` reads
performance.mark('stories-viewer:start');
const element = document.getElementById('app');
if (element) startApp(element);
