/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A generated style module's CSS as jsdom can apply it: written flat (`flattenSheet`), so a test that asks
// `getComputedStyle` what a rule sets reads every rule the module holds, nested or in a layer. jsdom lays out nothing: a
// size, a scroll or a hit is not computed. The flattening's canary: `_test/sheets-canary.test.ts` (dom § Tests).

import { readFileSync } from 'node:fs';
import { flattenSheet } from './flatten.js';

/** The CSS a generated module (`_generated/x.css.ts`) registers: the text of its template literal. */
export function generatedCss(modulePath: string): string {
  const text = readFileSync(modulePath, 'utf8');
  const open = text.indexOf('`', text.indexOf('defineStyles('));
  const close = text.lastIndexOf('`');
  if (open < 0 || close <= open) throw new Error(`${modulePath}: no CSS template in the module`);
  return text.slice(open + 1, close).replace(/\\([`\\$])/g, '$1');
}

/** A generated module's CSS as jsdom applies it: its layers unwrapped, its nesting written flat (`flattenSheet`). */
export function jsdomSheetText(modulePath: string): string {
  return flattenSheet(generatedCss(modulePath));
}

/** Puts a generated module's CSS in the document as jsdom applies it (`jsdomSheetText`); returns its removal. */
export function applyGeneratedSheet(modulePath: string): () => void {
  const style = document.createElement('style');
  style.textContent = jsdomSheetText(modulePath);
  document.head.append(style);
  return () => style.remove();
}
