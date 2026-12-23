/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The layers of @molstar/ui, one way: a module imports its own layer and the layers above it in the table, never one
// below, so an app that takes one part gets what the part is made of and nothing else. Every import of
// `packages/ui/core/src` is read, types and `import()` too: a type that points down ties the two folders as a value does.
// Tests, stories and `testing/` compose what they show and are not read. A folder the table does not name is an error, and so is an import that cannot
// be followed: one of the package's own that names no source, an `import()` of a path computed as it runs.
//
// Usage: node scripts/workspace/ui-layers.mjs

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import ts from '@typescript/typescript6';
import { importsFrom } from './imports.mjs';

/**
 * The table, the lowest layer first. An area is a folder of `src/`, or a module that stands in `src/` itself. `among`:
 * what an area may import beside itself in its own layer: `all`, or by area (one not named: none): areas, or a module by
 * its path.
 */
export const Layers = [
  {
    name: 'base',
    areas: [
      'keys',
      'text',
      'picture',
      'dom',
      'input',
      'icons',
      'state',
      'load-once',
      'contribution-list',
      'contribution-order',
    ],
    among: 'all',
  },
  { name: 'look', areas: ['styles'], among: {} },
  { name: 'parts', areas: ['components'], among: {} },
  {
    name: 'models with views',
    areas: ['forms', 'commands', 'log', 'history', 'status'],
    among: { forms: ['commands/fields'], status: ['log', 'commands'], history: ['log', 'commands'] },
  },
  { name: 'frames', areas: ['stage', 'shell'], among: {} },
];

/** Doors to other hosts: they import anything, and nothing imports them. */
export const Doors = ['elements', 'react'];

/** Not read: what composes the layers to show or to test them. */
const Composing = /(?:^|\/)(?:_test|_stories|testing)\//;

/** The area of a module, by its path under `src/`. */
const areaOf = (module) => module.split('/')[0].replace(/\.tsx?$/, '');

const layerOf = (area) => Layers.findIndex((l) => l.areas.includes(area));

/** Why an import from one module to another (paths under `src/`) goes the wrong way; undefined when it does not. */
export function wrongWay(from, to) {
  if (Composing.test(from)) return undefined;
  const a = areaOf(from);
  const b = areaOf(to);
  if (a === b) return Composing.test(to) ? 'only tests and stories import what composes the layers' : undefined;
  if (Composing.test(to)) return 'only tests and stories import what composes the layers';
  for (const x of [a, b]) if (layerOf(x) < 0 && !Doors.includes(x)) return `the table has no \`${x}\``;
  if (Doors.includes(b)) return `\`${b}\` is a door: nothing imports it`;
  if (Doors.includes(a)) return undefined;
  const la = Layers[layerOf(a)];
  const lb = Layers[layerOf(b)];
  if (la === lb)
    return la.among === 'all' || la.among[a]?.some((x) => x === b || x === to.replace(/\.tsx?$/, ''))
      ? undefined
      : `\`${a}\` and \`${b}\` stand beside one another`;
  return layerOf(b) < layerOf(a) ? undefined : `${la.name} do not import ${lb.name}`;
}

/** The `import()`s whose path `importsFrom` does not read: written as a template (`plain`), or computed. */
function otherImports(source) {
  const plain = [];
  const computed = [];
  const visit = (node) => {
    if (ts.isCallExpression(node) && node.expression.kind === ts.SyntaxKind.ImportKeyword) {
      const [of] = node.arguments;
      if (of && ts.isStringLiteralLike(of)) plain.push(of.text);
      else computed.push(node.getText(source));
    }
    ts.forEachChild(node, visit);
  };
  visit(source);
  return { plain, computed };
}

/**
 * Every import of the package's sources that names a module of it, as `{ from, to }` (paths under `src/`); one that
 * cannot be followed as `{ from, to, why }`, `to` as it is written.
 */
export function importsOf(root) {
  const src = path.resolve(root);
  const edges = new Map();
  const files = fs
    .readdirSync(src, { recursive: true, withFileTypes: true })
    .filter((f) => f.isFile() && /\.tsx?$/.test(f.name))
    .map((f) => path.join(f.parentPath, f.name));
  const known = new Set(files);
  const posix = (file) => path.relative(src, file).split(path.sep).join('/');
  for (const file of files) {
    const from = posix(file);
    if (Composing.test(from)) continue;
    const kind = file.endsWith('x') ? ts.ScriptKind.TSX : ts.ScriptKind.TS;
    const source = ts.createSourceFile(file, fs.readFileSync(file, 'utf8'), ts.ScriptTarget.Latest, true, kind);
    const { plain, computed } = otherImports(source);
    for (const to of computed)
      edges.set(`${from} -> ${to}`, {
        from,
        to,
        why: 'an `import()` of a path computed as it runs cannot be followed',
      });
    for (const specifier of new Set([...importsFrom(file, source).map((i) => i.specifier), ...plain])) {
      const own = /^@molstar\/ui(?:\/(.*))?$/.exec(specifier);
      if (!own && !specifier.startsWith('.')) continue;
      const base = own
        ? path.join(src, own[1] ?? '')
        : path.resolve(path.dirname(file), specifier.replace(/\.js$/, ''));
      const to = [`${base}.ts`, `${base}.tsx`, path.join(base, 'index.ts')].find((f) => known.has(f));
      if (to) edges.set(`${from} -> ${posix(to)}`, { from, to: posix(to) });
      else edges.set(`${from} -> ${specifier}`, { from, to: specifier, why: 'names no source of the package' });
    }
  }
  return [...edges.values()];
}

/** The imports that go the wrong way or cannot be followed, with why. */
export function breaches(edges) {
  return edges.flatMap(({ from, to, why: unread }) => {
    const why = unread ?? wrongWay(from, to);
    return why ? [{ from, to, why }] : [];
  });
}

const isMain = process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url);
if (isMain) {
  const here = path.dirname(fileURLToPath(import.meta.url));
  const errors = breaches(importsOf(path.join(here, '../../packages/ui/core/src'))).map(
    (b) => `${b.from} -> ${b.to}: ${b.why}`,
  );
  if (errors.length) {
    console.error(`@molstar/ui's layers (scripts/workspace/ui-layers.mjs):\n  ${errors.join('\n  ')}`);
    process.exitCode = 1;
  }
}
