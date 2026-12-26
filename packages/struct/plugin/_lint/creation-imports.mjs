/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// No feature's `init` awaits an `import()` (plugin › Lifecycle, Nothing queued): creation awaits each `init` in turn, so
// each such chunk is a round trip of its own before the plugin exists. Read from the plugin's sources: every object's
// `init`, what it awaits or returns, and the functions that calls, through its module and the plugin's (relative
// imports). Not followed: a method (`model.load()`), another package's function.
//
//   node packages/struct/plugin/_lint/creation-imports.mjs   (run by `pnpm lint` and a quick test)

import ts from '@typescript/typescript6';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const src = path.join(path.dirname(fileURLToPath(import.meta.url)), '../src');

/** The plugin's sources by path, tests left out. */
export function pluginSources() {
  return new Map(
    fs
      .readdirSync(src, { recursive: true, withFileTypes: true })
      .filter((e) => e.isFile() && e.name.endsWith('.ts'))
      .map((e) => path.join(e.parentPath, e.name))
      .filter((f) => !f.split(path.sep).includes('_test'))
      .map((f) => [f, fs.readFileSync(f, 'utf8')]),
  );
}

const isFunction = (n) =>
  ts.isFunctionExpression(n) || ts.isArrowFunction(n) || ts.isFunctionDeclaration(n) || ts.isMethodDeclaration(n);
const isImport = (n) => ts.isCallExpression(n) && n.expression.kind === ts.SyntaxKind.ImportKeyword;

/** Every node under `node`; nested functions only when `nested`. */
function* walk(node, nested) {
  yield node;
  const children = [];
  ts.forEachChild(node, (c) => {
    if (nested || !isFunction(c)) children.push(c);
  });
  for (const c of children) yield* walk(c, nested);
}

/** What a function's caller waits for: what it awaits, and what it returns (a returned function is not waited for). */
function awaited(fn) {
  if (!fn.body) return [];
  if (!ts.isBlock(fn.body)) return isFunction(fn.body) ? [] : [fn.body];
  const out = [];
  for (const n of walk(fn.body, false)) {
    if (ts.isAwaitExpression(n)) out.push(n.expression);
    if (ts.isReturnStatement(n) && n.expression && !isFunction(n.expression)) out.push(n.expression);
  }
  return out;
}

/** The `init`s of `sources` (path → text) that wait for an `import()`: `file:line`, the path relative to `from`. */
export function queuedImports(sources, from = process.cwd()) {
  const modules = new Map();
  const moduleOf = (file) => {
    let m = modules.get(file);
    if (m || !sources.has(file)) return m;
    const source = ts.createSourceFile(file, sources.get(file), ts.ScriptTarget.Latest, true);
    m = { source, names: new Map(), imports: new Map() };
    modules.set(file, m);
    for (const n of walk(source, true)) {
      // by name alone, whatever its scope: a name used twice in a file is read as either
      if ((ts.isVariableDeclaration(n) || ts.isFunctionDeclaration(n)) && n.name && ts.isIdentifier(n.name)) {
        const value = ts.isFunctionDeclaration(n) ? n : n.initializer;
        if (value) m.names.set(n.name.text, [...(m.names.get(n.name.text) ?? []), value]);
      } else if (ts.isBinaryExpression(n) && ts.isAssignmentOperator(n.operatorToken.kind) && ts.isIdentifier(n.left)) {
        m.names.set(n.left.text, [...(m.names.get(n.left.text) ?? []), n.right]);
      } else if (ts.isImportDeclaration(n) && n.moduleSpecifier.text.startsWith('.')) {
        const target = path.resolve(path.dirname(file), n.moduleSpecifier.text.replace(/\.js$/, '.ts'));
        const named = n.importClause?.namedBindings;
        if (named && ts.isNamedImports(named))
          for (const e of named.elements) m.imports.set(e.name.text, [target, (e.propertyName ?? e.name).text]);
      }
    }
    return m;
  };
  /** The values a name has in a module, each with the module it is in. */
  const valuesOf = (file, name) => {
    const m = moduleOf(file);
    const own = m?.names.get(name);
    if (own) return own.map((value) => [file, value]);
    const [target, exported] = m?.imports.get(name) ?? [];
    return target ? valuesOf(target, exported) : [];
  };
  const functionLoads = (file, fn, seen) => {
    if (seen.has(fn)) return false;
    seen.add(fn);
    return awaited(fn).some((e) => loads(file, e, seen));
  };
  /** Whether waiting for `expression` waits for an `import()`. */
  const loads = (file, expression, seen) => {
    for (const n of walk(expression, true)) {
      if (isImport(n)) return true;
      if (!ts.isIdentifier(n) || (ts.isPropertyAccessExpression(n.parent) && n.parent.name === n)) continue;
      const called = ts.isCallExpression(n.parent) && n.parent.expression === n;
      for (const [where, value] of valuesOf(file, n.text)) {
        if (isFunction(value)) {
          if (called && functionLoads(where, value, seen)) return true;
        } else if (!seen.has(value)) {
          // a promise kept in a name, or a loader made by a call (`lazyChunk(() => import(…))`)
          seen.add(value);
          if (loads(where, value, seen)) return true;
        }
      }
    }
    return false;
  };

  const out = [];
  for (const [file, text] of sources) {
    if (!/\binit\b/.test(text)) continue;
    const { source } = moduleOf(file);
    for (const n of walk(source, true)) {
      if (!ts.isObjectLiteralElement(n) || n.name?.text !== 'init' || !ts.isObjectLiteralExpression(n.parent)) continue;
      const value = ts.isPropertyAssignment(n) ? n.initializer : n;
      const waits = isFunction(value)
        ? functionLoads(file, value, new Set())
        : ts.isIdentifier(value) &&
          valuesOf(file, value.text).some(([w, v]) => isFunction(v) && functionLoads(w, v, new Set()));
      if (waits)
        out.push(`${path.relative(from, file)}:${source.getLineAndCharacterOfPosition(n.getStart()).line + 1}`);
    }
  }
  return out;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const found = queuedImports(pluginSources());
  if (found.length) {
    console.error(`An \`init\` that creation awaits waits for an \`import()\` (plugin › Lifecycle, Nothing queued):`);
    for (const f of found) console.error(`  ${f}`);
    process.exit(1);
  }
}
