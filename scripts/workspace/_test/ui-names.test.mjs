/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names `@molstar/ui`'s README, specs and comments give a reader to import: each is one a page can.

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';
import { expandExports, resolveExport } from '../exports.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../../packages/ui/core');
const { exports } = JSON.parse(fs.readFileSync(path.join(root, 'package.json'), 'utf8'));
const files = fs.readdirSync(root, { recursive: true }).map((f) => f.split(path.sep).join('/'));
const sources = files.filter((f) => f.startsWith('src/') && !f.includes('node_modules/'));
const keys = Object.keys(expandExports(exports, sources));

/** Whether a page can import `key`: a module by its name; with a `*` or a `<name>` in it, any of that shape. */
function importable(key) {
  if (/[*<]/.test(key)) {
    const shape = new RegExp(`^${key.replaceAll('.', '\\.').replaceAll('*', '.+').replace(/<\w+>/g, '[^/]+')}$`);
    return keys.some((k) => shape.test(k));
  }
  const target = resolveExport(exports, key);
  const source = typeof target === 'string' ? target : target?.['molstar-src'];
  return !!source && sources.includes(source.slice(2));
}

it('every name of the package a text of its own gives resolves', () => {
  const texts = ['README.md', 'AGENTS.md', ...sources.filter((f) => /\.(?:mdx?|tsx?|css)$/.test(f))];
  const wrong = [];
  let read = 0;
  for (const file of texts)
    for (const [, name] of fs
      .readFileSync(path.join(root, file), 'utf8')
      .matchAll(/@molstar\/ui\/([\w./*<>-]*[\w*>])/g)) {
      read++;
      if (!importable(`./${name}`)) wrong.push(`${file}: @molstar/ui/${name}`);
    }
  expect(read).toBeGreaterThan(100);
  expect(wrong).toEqual([]);
});

it('tells a name that is not there', () => {
  expect(['./shell', './components/no-such', './_test/readme.test', './no/<name>'].filter(importable)).toEqual([]);
  expect(['./dom', './shell/shell-view', './components/icon/lucide/<name>'].filter(importable)).toHaveLength(3);
});
