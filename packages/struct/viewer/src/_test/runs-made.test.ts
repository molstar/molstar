/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { globSync, readFileSync } from 'node:fs';
import { sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';

// A press says so (plugin › Commands › Runner, Who is told): a view’s run without an origin is told as the page’s own,
// to nobody.

/** Each call `at` finds in `files`, whole: `file:line` and its text. */
function calls(files: string, at: RegExp): [where: string, call: string][] {
  const cwd = fileURLToPath(new URL('..', import.meta.url));
  return globSync(files, { cwd, exclude: (f) => /_(test|stories)/.test(String(f)) }).flatMap((file) => {
    const source = readFileSync(cwd + file, 'utf8');
    return [...source.matchAll(at)].map((m): [string, string] => {
      let i = m.index + m[0].length;
      for (let open = 1; open && i < source.length; i++)
        open += '([{'.includes(source[i]) ? 1 : ')]}'.includes(source[i]) ? -1 : 0;
      return [`${file.split(sep).join('/')}:${source.slice(0, m.index).split('\n').length}`, source.slice(m.index, i)];
    });
  });
}

it('a run a view makes says whose it is; a read has nobody to tell', () => {
  const made = calls('**/*.{ts,tsx}', /(?:ommands|manager|Untyped|Grouped|UntypedRun)\)?\.(?:run|group)\(/g);
  expect(made.length).toBeGreaterThan(30);
  const read = /'[\w.-]+\.(?:list|pick|read-[\w-]+)'|dryRun|quiet: true/;
  // `signal`: a run's own, given on, has its origin
  const asOwn = made.filter(([, c]) => !read.test(c) && !/origin|person|pressed|options|signal|\bo\)$/.test(c));
  // `#read`, whose ids are its callers'
  expect(asOwn.filter(([at]) => !at.startsWith('views/selection/move-model.ts'))).toEqual([]);
});
