/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { builtinModules } from 'node:module';
// AST inspection only; builds and declaration checks use the native TypeScript 7 CLI.
import ts from '@typescript/typescript6';
import { expandExports, exportTargets, exportFiles, tsxBehindTsWildcard, tsxExportMessage } from './exports.mjs';
import { importsFrom } from './imports.mjs';
import { checkImportGraph, isOtherWorkspace } from './import-graph.mjs';
import { checkMigrationRecords } from './migration-records.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const inventory = JSON.parse(fs.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
const version = JSON.parse(fs.readFileSync(path.join(root, 'version.json'), 'utf8')).version;
const sourceOnly = process.argv.includes('--source-only');
const packages = inventory.packages ?? [];
const publicPackages = packages.filter((p) => p.private !== true);
const byName = new Map(packages.map((p) => [p.name, p]));
const errors = [];
const fields = ['dependencies', 'devDependencies', 'peerDependencies', 'optionalDependencies'];
const manifestCache = new Map();
if (!Array.isArray(inventory.packages)) errors.push('inventory.packages must be an array');
if (byName.size !== packages.length) errors.push('inventory contains duplicate package names');
if (new Set(packages.map((pkg) => pkg.path)).size !== packages.length)
  errors.push('inventory contains duplicate package paths');
for (const pkg of packages) {
  if (!pkg.name || !pkg.path || path.isAbsolute(pkg.path) || pkg.path.split(/[\\/]/).includes('..'))
    errors.push(`invalid package inventory entry: ${JSON.stringify(pkg)}`);
  // `pinnedBy`: the packages whose tests pin this package's output (the merge checks add them to a touched package's scope)
  if (pkg.pinnedBy !== undefined) {
    if (!Array.isArray(pkg.pinnedBy) || pkg.pinnedBy.some((n) => typeof n !== 'string'))
      errors.push(`${pkg.name}: pinnedBy must be an array of package names`);
    else
      for (const n of pkg.pinnedBy)
        if (!byName.has(n)) errors.push(`${pkg.name}: pinnedBy names ${n}, which is not in the inventory`);
  }
  const manifest = manifestFor(pkg);
  if (manifest && manifest.name !== pkg.name)
    errors.push(`${pkg.path}: manifest name ${manifest.name} != inventory name ${pkg.name}`);
}
function packageManifestPaths(dir, results = []) {
  for (const ent of fs.readdirSync(dir, { withFileTypes: true })) {
    // `.claude`: Claude Code's worktrees, other checkouts of this repository.
    if (
      ent.isDirectory() &&
      ['node_modules', '.git', '.pnpm-store', '.cache', 'build', 'lib', '.v6', '.claude'].includes(ent.name)
    )
      continue;
    const abs = path.join(dir, ent.name);
    if (ent.isDirectory() && isOtherWorkspace(abs)) continue;
    if (ent.isDirectory()) packageManifestPaths(abs, results);
    else if (ent.isFile() && ent.name === 'package.json' && abs !== path.join(root, 'package.json'))
      results.push(path.relative(root, path.dirname(abs)).split(path.sep).join('/'));
  }
  return results;
}
const inventoryPaths = new Set(packages.map((pkg) => pkg.path));
for (const manifestDir of packageManifestPaths(root))
  if (!inventoryPaths.has(manifestDir))
    errors.push(`package manifest missing from inventory: ${manifestDir}/package.json`);
function manifestFor(pkg) {
  if (!manifestCache.has(pkg.name)) {
    const file = path.join(root, pkg.path, 'package.json');
    manifestCache.set(pkg.name, fs.existsSync(file) ? JSON.parse(fs.readFileSync(file, 'utf8')) : undefined);
  }
  return manifestCache.get(pkg.name);
}
function resolveFile(file) {
  if (fs.existsSync(file) && fs.statSync(file).isFile()) return true;
  for (const ext of ['.js', '.mjs', '.cjs', '.d.ts', '.ts', '.tsx', '.json', '.css', '.scss']) {
    if (fs.existsSync(file + ext)) return true;
  }
  return ['index.js', 'index.d.ts', 'index.ts', 'index.tsx', 'index.css'].some((name) =>
    fs.existsSync(path.join(file, name)),
  );
}
function sourceCounterpart(pkg, target) {
  if (!target.startsWith('./lib/')) return undefined;
  const sourceBase = path.join(root, pkg.path, target.replace(/^\.\/lib\//u, 'src/'));
  const candidates = [sourceBase];
  for (const [from, to] of [
    ['.js', '.ts'],
    ['.js', '.tsx'],
    ['.mjs', '.mts'],
    ['.cjs', '.cts'],
    ['.d.ts', '.ts'],
    ['.d.ts', '.tsx'],
    ['.css', '.scss'],
    ['.css', '.sass'],
  ]) {
    if (sourceBase.endsWith(from)) candidates.push(sourceBase.slice(0, -from.length) + to);
  }
  return candidates.find(resolveFile);
}
function listFiles(dir, collected = []) {
  if (!fs.existsSync(dir)) return collected;
  for (const ent of fs.readdirSync(dir, { withFileTypes: true })) {
    if (['node_modules', '.git'].includes(ent.name)) continue;
    const abs = path.join(dir, ent.name);
    if (ent.isDirectory()) listFiles(abs, collected);
    else collected.push(abs);
  }
  return collected;
}
function validateExport(pkg, key, target, fromSource) {
  if (!target.startsWith('./') || target.split('/').includes('..')) {
    errors.push(`${pkg.name}: export ${key} target must stay package-local: ${target}`);
    return;
  }
  const dir = path.join(root, pkg.path);
  const output = path.resolve(dir, target);
  if (!resolveFile(output) && !((fromSource || /\.(css|scss)$/.test(target)) && sourceCounterpart(pkg, target)))
    errors.push(`${pkg.name}: export ${key} target does not resolve: ${target}`);
}
for (const pkg of publicPackages) {
  const manifest = manifestFor(pkg);
  if (!manifest) {
    errors.push(`${pkg.name}: missing manifest at ${pkg.path}/package.json`);
    continue;
  }
  if (manifest.name !== pkg.name) errors.push(`${pkg.path}: manifest name ${manifest.name} != ${pkg.name}`);
  if (manifest.version !== version) errors.push(`${pkg.name}: version ${manifest.version} != ${version}`);
  if (pkg.kind !== 'distribution') {
    if (!manifest.exports || typeof manifest.exports !== 'object' || !Object.keys(manifest.exports).length)
      errors.push(`${pkg.name}: public package has no exports map`);
    try {
      const dir = path.join(root, pkg.path);
      // `lib/` unbuilt (a fresh worktree) reads the sources the build would make it from, as `--source-only` does for
      // every package; a built `lib/` is read as it is, so a pattern whose outputs are missing still fails
      const fromSource = sourceOnly || !fs.existsSync(path.join(dir, 'lib'));
      const relative = (list) => list.map((file) => path.relative(dir, file).split(path.sep).join('/'));
      const files = exportFiles(
        relative(listFiles(path.join(dir, 'src'))),
        fromSource ? undefined : relative(listFiles(path.join(dir, 'lib'))),
        sourceOnly,
      );
      // A .tsx under a `./*` export to `.ts` sources: said with the entry to add, not as a target that does not resolve.
      const sources = files.filter((file) => file.startsWith('src/')).map((file) => file.slice('src/'.length));
      const tsx = tsxBehindTsWildcard(manifest.exports ?? {}, sources);
      for (const found of tsx) errors.push(tsxExportMessage(pkg.name, found));
      const reported = new Set(tsx.map((found) => found.key));
      for (const [key, value] of Object.entries(expandExports(manifest.exports ?? {}, files))) {
        if (reported.has(key)) continue;
        for (const target of exportTargets(value)) validateExport(pkg, key, target, fromSource);
      }
    } catch (error) {
      errors.push(`${pkg.name}: ${error.message}`);
    }
  }
}
for (const pkg of packages) {
  const manifest = manifestFor(pkg);
  if (!manifest) continue;
  for (const field of fields)
    for (const [name, range] of Object.entries(manifest[field] ?? {})) {
      if (byName.has(name) && range !== 'workspace:*')
        errors.push(`${pkg.name}: ${field}.${name} must use workspace:* (found ${range})`);
    }
}

const sourceFiles = new Map();
function scan(dir, pkg) {
  if (!fs.existsSync(dir)) return;
  for (const ent of fs.readdirSync(dir, { withFileTypes: true })) {
    const skipped = /^(node_modules|lib|dist|build|tests?|_test|__tests__|fixtures?)$/i.test(ent.name);
    if (ent.isDirectory() && skipped) continue;
    const abs = path.join(dir, ent.name);
    if (ent.isDirectory()) scan(abs, pkg);
    else if (/\.[cm]?tsx?$/.test(ent.name) && !/\.test\.[cm]?tsx?$/.test(ent.name)) sourceFiles.set(abs, pkg);
  }
}
for (const pkg of packages) scan(path.join(root, pkg.path, 'src'), pkg);
const graph = new Map(packages.map((pkg) => [pkg.name, new Set()]));
const sourceOwner = (file) => {
  let owner;
  for (const pkg of packages) {
    const dir = path.resolve(root, pkg.path);
    if (file === dir || file.startsWith(dir + path.sep)) {
      if (!owner || dir.length > path.resolve(root, owner.path).length) owner = pkg;
    }
  }
  return owner;
};
function packageName(specifier) {
  if (specifier.startsWith('@')) return specifier.split('/').slice(0, 2).join('/');
  return specifier.split('/')[0];
}
function ambientTypesPackage(name) {
  return name.startsWith('@') ? `@types/${name.slice(1).replace('/', '__')}` : `@types/${name}`;
}
for (const [file, pkg] of sourceFiles) {
  const text = fs.readFileSync(file, 'utf8');
  const source = ts.createSourceFile(
    file,
    text,
    ts.ScriptTarget.Latest,
    true,
    file.endsWith('x') ? ts.ScriptKind.TSX : ts.ScriptKind.TS,
  );
  const rel = path.relative(path.join(root, pkg.path), file).split(path.sep).join('/');
  for (const imported of importsFrom(file, source)) {
    const { specifier } = imported;
    if (specifier.startsWith('.')) {
      const target = path.resolve(path.dirname(file), specifier);
      const owner = sourceOwner(target);
      if (owner && owner.name !== pkg.name)
        errors.push(`${pkg.name}: cross-package relative import ${specifier} in ${rel} (resolves into ${owner.name})`);
      continue;
    }
    if (specifier.startsWith('#')) continue;
    const dependency = byName.get(packageName(specifier));
    if (dependency && dependency.name !== pkg.name) {
      const manifest = manifestFor(pkg);
      if (!manifest || !fields.some((field) => Object.hasOwn(manifest[field] ?? {}, dependency.name)))
        errors.push(`${pkg.name}: missing direct dependency on ${dependency.name} (${specifier} in ${rel})`);
      graph.get(pkg.name)?.add(dependency.name);
    } else if (!dependency && !specifier.startsWith('node:') && !ts.isExternalModuleNameRelative(specifier)) {
      // Astro's virtual modules (`astro:content`, ...) come from the `astro` package.
      const name = specifier.startsWith('astro:') ? 'astro' : packageName(specifier);
      if (builtinModules.includes(name) || builtinModules.includes(`node:${name}`) || name.startsWith('#')) continue;
      const manifest = manifestFor(pkg);
      if (name.startsWith('@molstar/'))
        errors.push(
          `${pkg.name}: imported workspace package ${name} is missing from inventory (${specifier} in ${rel})`,
        );
      else if (
        !manifest ||
        (!fields.some((field) => Object.hasOwn(manifest[field] ?? {}, name)) &&
          !(
            imported.typeOnly && fields.some((field) => Object.hasOwn(manifest[field] ?? {}, ambientTypesPackage(name)))
          ))
      )
        errors.push(`${pkg.name}: undeclared external import ${specifier} in ${rel}`);
    }
  }
}
const state = new Map(),
  stack = [];
function visit(name) {
  if (state.get(name) === 1) {
    errors.push(`package dependency cycle: ${stack.slice(stack.indexOf(name)).concat(name).join(' -> ')}`);
    return;
  }
  if (state.get(name) === 2) return;
  state.set(name, 1);
  stack.push(name);
  for (const child of graph.get(name) ?? []) visit(child);
  stack.pop();
  state.set(name, 2);
}
for (const pkg of packages) visit(pkg.name);
errors.push(...checkImportGraph({ root, packages }).errors);
errors.push(...checkMigrationRecords({ root }).errors);
if (errors.length) {
  const priority = (error) =>
    /package dependency cycle|cross-package relative import|missing direct dependency|undeclared external import|missing from inventory/.test(
      error,
    )
      ? 0
      : 1;
  const ordered = [...errors].sort((a, b) => priority(a) - priority(b));
  const shown = ordered.slice(0, 150);
  console.error(shown.join('\n'));
  if (ordered.length > shown.length)
    console.error(`... ${ordered.length - shown.length} additional validation errors omitted.`);
  process.exitCode = 1;
} else
  console.log(
    `Workspace manifests, ${sourceOnly ? 'source aliases' : 'compiled exports'}, direct imports, package graph, import graph and migration records are valid (${packages.length} packages).`,
  );
