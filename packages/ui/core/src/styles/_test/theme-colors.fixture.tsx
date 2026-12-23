/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `theme-colors.browser.ts` builds and loads in Chromium: a themed box and the colors a drawing reads in it.

import '../base.js';
import { resolveColors } from '../drawing.js';
import { adoptStyles } from '../registry.js';
import { watchTokens } from '../theme-change.js';

adoptStyles(document);
document.documentElement.setAttribute('data-msui-theme', 'dark');
const box = document.body.appendChild(document.createElement('div'));
box.style.cssText = 'width:100px;height:20px;--mark:light-dark(#010203, #040506)';

let told = 0;
let mark: number | undefined;
watchTokens(box, ['--mark'], (t) => {
  told++;
  mark = t.colors['--mark']?.[0];
});

const fixture = {
  resolve: (values: string[]) => resolveColors(box, values).map((c) => c?.[0]),
  told: () => ({ told, mark }),
  /** Runs a host's change of the page's root. */
  host: (attribute: string, value: string) => document.documentElement.setAttribute(attribute, value),
};
export type ThemeColorsPage = typeof fixture;
(window as unknown as { themeColors: ThemeColorsPage }).themeColors = fixture;
