/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names `@molstar/ui`'s README, specs and comments give a reader to import: each is one a page can.

import { execFileSync } from 'node:child_process';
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

/** The names a module of the sources exports, types too (the formatter writes one declaration a line). */
function exported(file) {
  const text = fs.readFileSync(path.join(root, file), 'utf8');
  const names = new Set();
  const declared =
    /^export (?:declare )?(?:abstract )?(?:async )?(?:function\*?|const enum|const|let|class|interface|type|enum|namespace) (\w+)/gm;
  for (const [, name] of text.matchAll(declared)) names.add(name);
  for (const [, list] of text.matchAll(/^export (?:type )?\{([^}]*)\}/gm))
    for (const [, as] of named(list)) names.add(as);
  for (const [, as, from] of text.matchAll(/^export (?:type )?\* (?:as (\w+) )?from '(\.[^']+)'/gm)) {
    if (as) names.add(as);
    else for (const name of exported(sourceOf(path.posix.join(path.posix.dirname(file), from)))) names.add(name);
  }
  return names;
}
const sourceOf = (js) => ['.ts', '.tsx'].map((e) => js.replace(/\.js$/, e)).find((f) => sources.includes(f));

/** What `a, type B as C` names: each as it is there and as it is called here. */
const named = (list) =>
  list
    .replace(/\/\/.*$/gm, '')
    .split(',')
    .map((n) => n.trim().replace(/^type /, ''))
    .filter(Boolean)
    .map((n) => [n.split(' as ')[0], n.split(' as ').at(-1)]);

/** What a text gives that is not there: a module, or a name an import statement takes from one. */
function wrongIn(text) {
  const wrong = [];
  for (const [, name] of text.matchAll(/@molstar\/ui\/([\w./*<>-]*[\w*>])/g))
    if (!importable(`./${name}`)) wrong.push(`@molstar/ui/${name}`);
  for (const [, list, name] of text.matchAll(/import (?:type )?\{([^}]*)\} from ['"]@molstar\/ui\/([\w./-]+)['"]/g)) {
    if (!importable(`./${name}`)) continue;
    const has = exported(resolveExport(exports, `./${name}`)['molstar-src'].slice(2));
    for (const [n] of named(list)) if (!has.has(n)) wrong.push(`${n} of @molstar/ui/${name}`);
  }
  return wrong;
}

/** The comments of a source, their stars off. */
const comments = (text) =>
  [...text.matchAll(/\/\*[\s\S]*?\*\/|^\s*\/\/.*$/gm)].map((m) => m[0].replace(/^\s*(?:\*|\/\/) ?/gm, '')).join('\n');

it('every name of the package its own texts give is there', () => {
  const wrong = [];
  let read = 0;
  for (const file of ['README.md', 'AGENTS.md', ...sources.filter((f) => /\.(?:mdx?|tsx?|css)$/.test(f))]) {
    const text = fs.readFileSync(path.join(root, file), 'utf8');
    if (!text.includes('@molstar/ui/')) continue;
    read++;
    wrong.push(...wrongIn(/\.mdx?$/.test(file) ? text : comments(text)).map((w) => `${file}: ${w}`));
  }
  expect(read).toBeGreaterThan(20);
  expect(wrong).toEqual([]);
});

it("every name of the package the other packages' documents give is there", () => {
  const repo = path.resolve(root, '../../..');
  const documents = execFileSync(
    'git',
    ['grep', '-l', '@molstar/ui/', '--', '*.md', '*.mdx', ':!.scaffolds', ':!.changelogs'],
    {
      cwd: repo,
      encoding: 'utf8',
    },
  );
  const wrong = documents
    .trim()
    .split('\n')
    .flatMap((f) => wrongIn(fs.readFileSync(path.join(repo, f), 'utf8')).map((w) => `${f}: ${w}`));
  expect(wrong).toEqual([]);
});

it('tells what is not there', () => {
  expect(['./shell', './components/no-such', './_test/readme.test', './no/<name>'].filter(importable)).toEqual([]);
  expect(['./dom', './shell/shell-view', './components/icon/lucide/<name>'].filter(importable)).toHaveLength(3);
  const text = `import { For, type Nope } from '@molstar/ui/dom';
import { type TableColumn, Tabel as T } from "@molstar/ui/components/table/table";`;
  expect(wrongIn(text)).toEqual(['Nope of @molstar/ui/dom', 'Tabel of @molstar/ui/components/table/table']);
});
