/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// No read of an address goes past the asset manager, which the read policy judges: an address may be a stranger's (a
// session's, a document's). Biome's `noRestrictedGlobals` (`biome.json`) refuses the bare names in the layers, the engine
// and Struct*; this check adds what it does not see: the same through `globalThis`, `window` or `self`,
// `navigator.sendBeacon`, and the extensions, whose known reads are named here.
//
// Usage: node scripts/workspace/direct-reads.mjs

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import ts from '@typescript/typescript6';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');

/** What is read: the packages a cell's params reach. */
const Folders = ['core', 'io', 'model', 'graphics', 'engine', 'struct', 'extensions'].map((f) => `packages/${f}`);

/** The files that read by themselves, and why each may. */
export const Known = {
  'packages/core/src/util/assets-conformance.ts': 'a test kit: puts a fake `fetch` in place',
  'packages/struct/mvs/builder/src/mvs-data.ts': "the standalone builder's archive writer: the caller may give its own",
  'packages/extensions/sb-ncbr/src/tunnels/actions.ts': 'v5 only',
  'packages/extensions/sb-ncbr/src/tunnels/behavior.ts': 'v5 only',
  'packages/extensions/sb-ncbr/src/tunnels/examples.ts': 'v5 only',
  'packages/extensions/meshes/src/mesh-streaming/behavior.ts': 'v5 only',
  'packages/extensions/volumes-and-segmentations/src/external-api.ts': 'v5 only',
  'packages/extensions/volumes-and-segmentations/src/volseg-api/api.ts': 'v5 only',
  'packages/extensions/bond-orders/benchmark/src/ccd.ts': 'a script run by hand',
  'packages/extensions/bond-orders/benchmark/src/rcsb.ts': 'a script run by hand',
};

const Names = new Set(['fetch', 'XMLHttpRequest', 'Image', 'Audio', 'WebSocket', 'EventSource']);
const Hosts = new Set(['globalThis', 'window', 'self']);
const Mentions = /\b(?:fetch|XMLHttpRequest|Image|Audio|WebSocket|EventSource|sendBeacon)\b/;

/** The reads of a source by itself, `{ line, what }`; `bare`: the plain names too (one the file declares is its own). */
export function directReads(name, text, bare) {
  if (!Mentions.test(text)) return [];
  const source = ts.createSourceFile(name, text, ts.ScriptTarget.Latest, true);
  const found = [];
  const called = [];
  const own = new Set();
  const line = (n) => source.getLineAndCharacterOfPosition(n.getStart(source)).line + 1;
  const member = (host, prop, n) => {
    const on = ts.isIdentifier(host) ? host.text : undefined;
    if (prop === 'sendBeacon' || (Hosts.has(on) && Names.has(prop)))
      found.push({ line: line(n), what: `${host.getText(source)}.${prop}` });
  };
  const visit = (n) => {
    // a type (`typeof globalThis.fetch`) reads nothing
    if (ts.isTypeNode(n)) return;
    if (ts.isPropertyAccessExpression(n)) member(n.expression, n.name.text, n);
    else if (ts.isElementAccessExpression(n) && ts.isStringLiteralLike(n.argumentExpression))
      member(n.expression, n.argumentExpression.text, n);
    else if ((ts.isCallExpression(n) || ts.isNewExpression(n)) && ts.isIdentifier(n.expression)) {
      if (Names.has(n.expression.text)) called.push({ line: line(n), what: n.expression.text });
    } else if (n.name && ts.isIdentifier(n.name) && ts.isDeclarationStatement(n)) own.add(n.name.text);
    if (
      (ts.isVariableDeclaration(n) || ts.isParameter(n) || ts.isBindingElement(n) || ts.isImportSpecifier(n)) &&
      ts.isIdentifier(n.name)
    )
      own.add(n.name.text);
    ts.forEachChild(n, visit);
  };
  visit(source);
  if (bare) found.push(...called.filter((c) => !own.has(c.what)));
  return found.sort((a, b) => a.line - b.line);
}

function* sources(dir) {
  for (const e of fs.readdirSync(dir, { withFileTypes: true })) {
    const full = path.join(dir, e.name);
    if (e.isDirectory()) {
      if (!['node_modules', 'lib', 'build', '_test', '_stories', '_measure', 'storybook'].includes(e.name))
        yield* sources(full);
    } else if (/\.tsx?$/.test(e.name) && !/\.(?:d|stories)\.tsx?$/.test(e.name)) yield full;
  }
}

function main() {
  const problems = [];
  const seen = new Set();
  for (const folder of Folders)
    for (const file of sources(path.join(root, folder))) {
      const name = path.relative(root, file).split(path.sep).join('/');
      const reads = directReads(name, fs.readFileSync(file, 'utf8'), folder === 'packages/extensions');
      if (!reads.length) continue;
      seen.add(name);
      if (!Known[name]) for (const r of reads) problems.push(`${name}:${r.line}: ${r.what}`);
    }
  const gone = Object.keys(Known).filter((name) => !seen.has(name));
  if (problems.length)
    console.error(
      `Reads past the asset manager, unjudged by the read policy (use \`plugin.managers.asset\` or \`plugin.fetch\`):\n  ${problems.join('\n  ')}`,
    );
  if (gone.length)
    console.error(`Known in direct-reads.mjs, and read nothing now (remove them):\n  ${gone.join('\n  ')}`);
  if (problems.length || gone.length) process.exit(1);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
