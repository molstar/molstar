/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * The workspace's package graph, read from `inventory.json` and the packages' manifests: one place for what the
 * workspace checks, the packer and the smoke consumers walk.
 *
 * A node is a package with its inventory entry (`kind`, `private`), its manifest and its role:
 * - `library`: a layer or module others build on (`kind: library`); depended on with `workspace:^`;
 * - `extension`: plugs into an app's plugin (`kind: extension`); takes the libraries it plugs into as peers;
 * - `leaf`: what an app or a user installs and runs (`app`, `distribution`, `cli`, `server`);
 * - `internal`: never published (`docs`, `example`, `node-example`, `tests`, `smoke`, `storybook`).
 * An edge is one internal dependency of a package: `{ from, to, field, range, optional }`, `field` one of
 * `dependencies`, `peerDependencies`, `optionalDependencies`, `devDependencies`; `optional` a peer marked optional in
 * `peerDependenciesMeta` (an extension's Struct* entry: only an app that uses that entry installs it).
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

export const repoRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');

export const DependencyFields = ['dependencies', 'peerDependencies', 'optionalDependencies', 'devDependencies'];
/** The fields a consumer installs: what a published package needs at run time. */
export const RuntimeFields = ['dependencies', 'peerDependencies', 'optionalDependencies'];

const Roles = {
  library: 'library',
  extension: 'extension',
  app: 'leaf',
  distribution: 'leaf',
  cli: 'leaf',
  server: 'leaf',
};

/** The role of an inventory kind (see the module comment). */
export function roleOf(kind) {
  return Roles[kind] ?? 'internal';
}

/**
 * Reads the graph. `options.inventory` and `options.readManifest(pkg)` replace the files (tests).
 */
export function loadPackageGraph(options = {}) {
  const root = options.root ?? repoRoot;
  const inventory =
    options.inventory ?? JSON.parse(fs.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
  const readManifest =
    options.readManifest ??
    ((pkg) => {
      const file = path.join(root, pkg.path, 'package.json');
      return fs.existsSync(file) ? JSON.parse(fs.readFileSync(file, 'utf8')) : undefined;
    });
  const nodes = new Map();
  for (const pkg of inventory.packages ?? []) {
    nodes.set(pkg.name, {
      name: pkg.name,
      path: pkg.path,
      kind: pkg.kind,
      private: pkg.private === true,
      role: roleOf(pkg.kind),
      manifest: readManifest(pkg),
    });
  }
  const edges = [];
  for (const node of nodes.values()) {
    for (const field of DependencyFields) {
      for (const [to, range] of Object.entries(node.manifest?.[field] ?? {})) {
        if (!nodes.has(to)) continue;
        const optional = field === 'peerDependencies' && node.manifest.peerDependenciesMeta?.[to]?.optional === true;
        edges.push({ from: node.name, to, field, range, optional });
      }
    }
  }
  return new PackageGraph(nodes, edges);
}

export class PackageGraph {
  constructor(nodes, edges) {
    /** @type {Map<string, { name: string, path: string, kind: string, private: boolean, role: string, manifest: any }>} */
    this.nodes = nodes;
    /** @type {{ from: string, to: string, field: string, range: string }[]} */
    this.edges = edges;
  }

  get publicNodes() {
    return [...this.nodes.values()].filter((node) => !node.private);
  }

  /** The internal edges out of `name`, in the given fields (default: what a consumer installs). */
  edgesFrom(name, fields = RuntimeFields) {
    return this.edges.filter((edge) => edge.from === name && fields.includes(edge.field));
  }

  /** The internal edges into `name`, in the given fields. */
  edgesTo(name, fields = RuntimeFields) {
    return this.edges.filter((edge) => edge.to === name && fields.includes(edge.field));
  }

  dependenciesOf(name, fields = RuntimeFields) {
    return [...new Set(this.edgesFrom(name, fields).map((edge) => edge.to))];
  }

  dependentsOf(name, fields = RuntimeFields) {
    return [...new Set(this.edgesTo(name, fields).map((edge) => edge.from))];
  }

  /** The roots and everything they reach through `fields`, the roots included. */
  closure(roots, fields = RuntimeFields) {
    const seen = new Set();
    const visit = (name) => {
      if (seen.has(name)) return;
      seen.add(name);
      for (const dep of this.dependenciesOf(name, fields)) visit(dep);
    };
    for (const name of roots) visit(name);
    return seen;
  }

  /** One path of edges from `from` to `to` through `fields` (shortest), or undefined. */
  pathBetween(from, to, fields = RuntimeFields) {
    const previous = new Map([[from, undefined]]);
    const queue = [from];
    while (queue.length) {
      const name = queue.shift();
      if (name === to) break;
      for (const edge of this.edgesFrom(name, fields)) {
        if (previous.has(edge.to)) continue;
        previous.set(edge.to, edge);
        queue.push(edge.to);
      }
    }
    if (!previous.has(to)) return undefined;
    const path = [];
    for (let edge = previous.get(to); edge; edge = previous.get(edge.from)) path.unshift(edge);
    return path;
  }

  /** The cycles through `fields`, each as the list of names around it; an edge `except` accepts is not followed. */
  cycles(fields = RuntimeFields, except = (_edge) => false) {
    const state = new Map();
    const stack = [];
    const found = [];
    const visit = (name) => {
      if (state.get(name) === 1) {
        found.push([...stack.slice(stack.indexOf(name)), name]);
        return;
      }
      if (state.get(name) === 2) return;
      state.set(name, 1);
      stack.push(name);
      for (const edge of this.edgesFrom(name, fields)) if (!except(edge)) visit(edge.to);
      stack.pop();
      state.set(name, 2);
    };
    for (const name of this.nodes.keys()) visit(name);
    return found;
  }

  /**
   * Layers: a package's layer is one more than its deepest dependency's (0 with none), so a dependency is always in
   * an earlier layer. Listed in layer order, the packages are a publish order. Names in a cycle are left out.
   */
  layers(names = [...this.nodes.keys()], fields = RuntimeFields) {
    const included = new Set(names);
    const depth = new Map();
    const visiting = new Set();
    const depthOf = (name) => {
      if (depth.has(name)) return depth.get(name);
      if (visiting.has(name)) return Number.NaN;
      visiting.add(name);
      let d = 0;
      for (const dep of this.dependenciesOf(name, fields)) {
        if (included.has(dep)) d = Math.max(d, depthOf(dep) + 1);
      }
      visiting.delete(name);
      depth.set(name, d);
      return d;
    };
    const result = [];
    for (const name of names) {
      const d = depthOf(name);
      if (Number.isNaN(d)) continue;
      (result[d] ??= []).push(name);
    }
    return result.map((layer) => (layer ?? []).sort());
  }
}
