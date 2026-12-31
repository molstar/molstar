/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Every `msui-*` class the viewer's code names is defined by `@molstar/ui`'s compiled stylesheets or the viewer's own
// (`ViewerCss`, a view's `defineStyles`), as ui's own check (ui styles §9): a class used and never defined draws nothing, silently. Read from the
// sources, in class contexts only: `class=` and `className` literals (both branches of a conditional), `classList`
// calls and `.msui-*` selectors; an id prefix, a tag, a custom property or a data attribute is not a class. ui's
// stylesheets are read where the viewer's dependency is installed (its compiled modules carry the CSS text).

import { existsSync, readdirSync, readFileSync, realpathSync } from 'node:fs';
import { join, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import { ViewerCss } from '../theme.js';

const src = fileURLToPath(new URL('../', import.meta.url));
const walk = (dir: string, out: string[] = []): string[] => {
  for (const e of readdirSync(dir, { withFileTypes: true })) {
    const full = join(dir, e.name);
    if (e.isDirectory()) {
      if (e.name !== 'node_modules') walk(full, out);
    } else out.push(full);
  }
  return out;
};

/** The classes `@molstar/ui`'s compiled stylesheets define, and the viewer's own. */
const defined = new Set<string>();
const ui = realpathSync(fileURLToPath(new URL('../../node_modules/@molstar/ui', import.meta.url)));
const uiStyles = existsSync(join(ui, 'src')) ? join(ui, 'src') : join(ui, 'lib');
for (const f of walk(uiStyles).filter((f) => f.split(sep).includes('_generated') && /\.css\.[jt]s$/.test(f))) {
  for (const m of readFileSync(f, 'utf8').matchAll(/\.(msui-[\w-]+)/g)) defined.add(m[1]);
}
for (const m of ViewerCss.matchAll(/\.(msui-[\w-]+)/g)) defined.add(m[1]);
const sources = walk(src).filter((f) => /\.tsx?$/.test(f) && !f.split(sep).includes('_generated'));
// a view's own stylesheet: the CSS text of its `defineStyles(id, `…`)`
for (const f of sources) {
  for (const css of readFileSync(f, 'utf8').matchAll(/\bdefineStyles\(\s*['"][^'"]*['"],\s*`([^`]*)`/g))
    for (const m of css[1].matchAll(/\.(msui-[\w-]+)/g)) defined.add(m[1]);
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

describe('the viewer’s msui classes', () => {
  it('reads the defined set from ui’s compiled stylesheets', () => {
    for (const c of ['msui-muted', 'msui-header', 'msui-surface', 'msui-root']) expect(defined).toContain(c);
  });

  it('names no class that no stylesheet defines', () => {
    const missing = new Map<string, Set<string>>();
    for (const f of sources.filter((f) => f !== fileURLToPath(import.meta.url))) {
      for (const cls of classesIn(readFileSync(f, 'utf8'))) {
        if (defined.has(cls)) continue;
        if (!missing.has(cls)) missing.set(cls, new Set());
        missing.get(cls)!.add(f.slice(src.length));
      }
    }
    expect([...missing].map(([cls, where]) => `${cls}: ${[...where].sort().join(', ')}`)).toEqual([]);
  });
});
