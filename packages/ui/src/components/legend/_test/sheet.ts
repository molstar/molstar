/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { classes } from '../_generated/legend.module.css.js';

/**
 * The legend's stylesheet as jsdom can apply it, put in the document: its top-level rules with their generated class
 * names, the nested ones (`&`, a nested `@media`) dropped, outside the `@layer` the generated module wraps them in
 * (jsdom applies neither). Read so a test asks `getComputedStyle` what a rule sets, not the CSS text. jsdom lays out
 * nothing: a size, a scroll or a hit is not computed. Returns its removal.
 */
export function applyLegendSheet(): () => void {
  const source = readFileSync(path.join(import.meta.dirname, '../legend.module.css'), 'utf8').replace(
    /\/\*[\s\S]*?\*\//g,
    '',
  );
  const rules: string[] = [];
  let depth = 0;
  let selector = '';
  let body = '';
  let start = 0;
  for (let i = 0; i < source.length; i++) {
    const ch = source[i];
    if (ch === '{') {
      if (depth === 0) {
        selector = source.slice(start, i).trim();
        body = '';
      } else if (depth === 1) body = body.replace(/[^;]*$/, '');
      depth++;
      start = i + 1;
    } else if (ch === '}') {
      depth--;
      if (depth === 0) {
        body += source.slice(start, i);
        rules.push(`${selector} {${body}}`);
      }
      start = i + 1;
    } else if (ch === ';' && depth === 1) {
      body += source.slice(start, i + 1);
      start = i + 1;
    }
  }
  const named = rules
    .join('\n')
    .replace(/\.([a-zA-Z]+)\b/g, (m, name: string) =>
      name in classes ? `.${classes[name as keyof typeof classes]}` : m,
    );
  const style = document.createElement('style');
  style.textContent = named;
  document.head.append(style);
  return () => style.remove();
}
