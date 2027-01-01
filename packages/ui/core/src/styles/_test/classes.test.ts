/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Every `msui-*` class the package's code, stories and tests name is defined by one of its stylesheets (styles §9): a
// class used and never defined draws nothing, silently (a secondary-text class once read by ten callers drew them all
// at full ink). Read from the sources, in class contexts only: `class=` and `className` literals (both branches of a
// conditional), `classList` calls and `.msui-*` selectors; an id prefix, a tag, a custom property or a data attribute
// is not a class.

import { readdirSync, readFileSync } from 'node:fs';
import { join, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';

const src = fileURLToPath(new URL('../../', import.meta.url));
const walk = (dir: string, out: string[] = []): string[] => {
  for (const e of readdirSync(dir, { withFileTypes: true })) {
    const full = join(dir, e.name);
    if (e.isDirectory()) walk(full, out);
    else out.push(full);
  }
  return out;
};
const files = walk(src);

/** The classes and keyframes the compiled stylesheets define (their generated modules carry the CSS text). */
const defined = new Set<string>();
for (const f of files.filter((f) => f.split(sep).includes('_generated') && f.endsWith('.css.ts'))) {
  for (const m of readFileSync(f, 'utf8').matchAll(/\.(msui-[\w-]+)/g)) defined.add(m[1]);
}

const Token = /(?<![\w-])msui-[\w-]*\w(?![\w-])/g;
const Contexts = [
  /\bclass(?:Name)?\s*=\s*\{?\s*(["'`])((?:(?!\1).)*)\1/g,
  // an expression: the rest of its line (a template's `${}` closes no brace here)
  /\bclass(?:Name)?\s*=\s*\{([^\n]*)/g,
  /\bclassList\.\w+\(([^)\n]*)\)/g,
];

/** The `msui-*` classes a source names, in class contexts. */
function classesIn(text: string): string[] {
  const out: string[] = [];
  for (const re of Contexts) {
    for (const m of text.matchAll(re)) for (const t of (m[2] ?? m[1]).matchAll(Token)) out.push(t[0]);
  }
  for (const m of text.matchAll(/(?<![\w-])\.(msui-[\w-]*\w)(?![\w-])/g)) out.push(m[1]);
  return out;
}

/** Where each undefined class is named. */
function undefinedClasses(): Map<string, Set<string>> {
  const out = new Map<string, Set<string>>();
  for (const f of files.filter(
    (f) => /\.tsx?$/.test(f) && !f.split(sep).includes('_generated') && f !== fileURLToPath(import.meta.url),
  )) {
    for (const cls of classesIn(readFileSync(f, 'utf8'))) {
      if (defined.has(cls)) continue;
      if (!out.has(cls)) out.set(cls, new Set());
      out.get(cls)!.add(f.slice(src.length));
    }
  }
  return out;
}

describe('msui classes', () => {
  it('reads the defined set from the compiled stylesheets', () => {
    for (const c of ['msui-muted', 'msui-header', 'msui-surface', 'msui-view-row-row']) expect(defined).toContain(c);
  });

  it('reads classes in class contexts only', () => {
    const text = [
      `<div class="msui-a msui-b" />`,
      `<div class={on ? \`msui-c \${x}\` : 'msui-d'} />`,
      `el.classList.toggle('msui-e', on);`,
      `root.querySelector('[data-x] .msui-f');`,
      `const id = uniqueId('msui-id'); const tag = 'msui-tag'; el.style.setProperty('--msui-v', '1');`,
      `const c = (n: string) => \`\\\\.msui-prefix-\${n}\`; <div data-msui-shell="" />`,
    ].join('\n');
    expect(classesIn(text).sort()).toEqual(['msui-a', 'msui-b', 'msui-c', 'msui-d', 'msui-e', 'msui-f']);
  });

  it('names no class that no stylesheet defines', () => {
    const missing = [...undefinedClasses()].map(([cls, where]) => `${cls}: ${[...where].sort().join(', ')}`);
    expect(missing).toEqual([]);
  });
});
