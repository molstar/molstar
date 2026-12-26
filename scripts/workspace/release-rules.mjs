/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * The release rules over the package graph (`package-graph.mjs`), run by `pnpm version:check`:
 *
 * 1. Every public package has the release version of `version.json`: the packages release together.
 * 2. Every internal range is `workspace:^`, packed as `^<version>`: one copy of a package where versions overlap.
 * 3. A public package needs no private one at run time: a consumer could not install it.
 * 4. A public extension takes the libraries it uses as peers (each also a dev dependency, for the workspace): the app
 *    owns the one plugin an extension plugs into.
 * 5. Who depends on a package with peers depends on its peers too: peers are not installed for it. An optional peer
 *    (`peerDependenciesMeta`) is the dependent's choice: an extension's Struct* entry.
 * 6. A public package's external runtime ranges are ranges, not exact versions (`catalog:` read from
 *    `pnpm-workspace.yaml`), unless `ExactPins` says why: a consumer's copy is shared with ours.
 * 7. Every public package carries what npm shows and needs: a description, keywords (`molstar` among them), `MIT`,
 *    `repository.directory`, `engines.node`, `publishConfig` (`access: public`, the version's dist-tag), a README and a
 *    LICENSE.
 * 8. No cycle among the dependencies of any kind, dev ones too: a test that needs a package above its own lives in that
 *    package (or in one above both), unless `DevCycles` says why.
 */

import fs from 'node:fs';
import path from 'node:path';
import { DependencyFields, RuntimeFields } from './package-graph.mjs';

/** External runtime dependencies allowed an exact version, each with its reason. */
export const ExactPins = {};

/** Dev dependencies on a package above, each with its reason: no cycle is looked for through them. */
export const DevCycles = {
  '@molstar/engine-headless': {
    '@molstar/debug-helpers-extension': "the WebGPU tests' fixtures are the headless engine's, which exports no tests",
    '@molstar/geo-export-extension': "the WebGPU tests' fixtures are the headless engine's, which exports no tests",
  },
};

export const InternalRange = 'workspace:^';
export const NodeEngine = '>=22.13.0';
export const RepositoryUrl = 'git+https://github.com/molstar/molstar.git';

/** The npm dist-tag of a version: the first prerelease identifier (`6.0.0-dev.1`: `dev`), else `latest`. */
export function distTagOf(version) {
  const prerelease = /^\d+\.\d+\.\d+-([0-9A-Za-z-]+)/.exec(version);
  return prerelease ? prerelease[1] : 'latest';
}

/** The default catalog of `pnpm-workspace.yaml` (`catalog:`), name to range. */
export function readCatalog(root) {
  const text = fs.readFileSync(path.join(root, 'pnpm-workspace.yaml'), 'utf8');
  const catalog = {};
  let inside = false;
  for (const line of text.split(/\r?\n/)) {
    if (/^catalog:\s*$/.test(line)) {
      inside = true;
      continue;
    }
    if (inside && /^\S/.test(line)) break;
    const entry = inside && /^\s+['"]?([^'"\s:][^'":]*)['"]?\s*:\s*['"]?([^'"#]+?)['"]?\s*(#.*)?$/.exec(line);
    if (entry) catalog[entry[1]] = entry[2];
  }
  return catalog;
}

const isExact = (range) => /^=?\d+\.\d+\.\d+(-[0-9A-Za-z.-]+)?$/.test(range.trim());

/**
 * The rule violations of the graph, as messages. `options`: `version` (the release version), `root` (for the files a
 * package must hold; omitted, not checked), `catalog` (name to range; omitted, read from `root`).
 */
export function checkReleaseRules(graph, options) {
  const { version, root } = options;
  const catalog = options.catalog ?? (root ? readCatalog(root) : {});
  const errors = [];
  const tag = distTagOf(version);

  for (const node of graph.nodes.values()) {
    const manifest = node.manifest;
    if (!manifest) {
      if (!node.private) errors.push(`${node.name}: missing manifest at ${node.path}/package.json`);
      continue;
    }

    // 2. internal ranges
    for (const edge of graph.edgesFrom(node.name, DependencyFields))
      if (edge.range !== InternalRange)
        errors.push(`${node.name}: ${edge.field}.${edge.to} must be ${InternalRange} (found ${edge.range})`);

    // 5. peers of what it depends on
    const declared = new Set(
      Object.keys({
        ...manifest.dependencies,
        ...manifest.peerDependencies,
        ...manifest.optionalDependencies,
        ...manifest.devDependencies,
      }),
    );
    for (const dep of graph.dependenciesOf(node.name, ['dependencies', 'optionalDependencies', 'devDependencies'])) {
      const peers = graph.edgesFrom(dep, ['peerDependencies']).filter((edge) => !edge.optional);
      for (const peer of peers.map((edge) => edge.to))
        if (peer !== node.name && !declared.has(peer))
          errors.push(`${node.name}: depends on ${dep}, which takes ${peer} as a peer; declare ${peer} too`);
    }

    if (node.private) continue;

    // 1. the release version
    if (manifest.version !== version) errors.push(`${node.name}: version ${manifest.version} should be ${version}`);

    // 3. no private package at run time
    for (const edge of graph.edgesFrom(node.name, RuntimeFields))
      if (graph.nodes.get(edge.to)?.private)
        errors.push(`${node.name}: ${edge.field}.${edge.to} is private; a consumer cannot install it`);

    // 4. extensions take libraries as peers
    if (node.role === 'extension') {
      for (const edge of graph.edgesFrom(node.name, ['dependencies', 'optionalDependencies']))
        if (graph.nodes.get(edge.to)?.role === 'library')
          errors.push(
            `${node.name}: ${edge.to} is a library an extension plugs into: a peer dependency (and a dev dependency)`,
          );
      for (const edge of graph.edgesFrom(node.name, ['peerDependencies']))
        if (!Object.hasOwn(manifest.devDependencies ?? {}, edge.to))
          errors.push(`${node.name}: peer ${edge.to} is also a dev dependency, for the workspace`);
    }

    // 6. external ranges
    for (const field of RuntimeFields) {
      for (const [name, spec] of Object.entries(manifest[field] ?? {})) {
        if (graph.nodes.has(name) || Object.hasOwn(ExactPins, name)) continue;
        const range = spec === 'catalog:' || spec === 'catalog:default' ? catalog[name] : spec;
        if (range === undefined)
          errors.push(`${node.name}: ${field}.${name} is catalog: but the catalog has no ${name}`);
        else if (isExact(range))
          errors.push(
            `${node.name}: ${field}.${name} is the exact version ${range}; publish a range (^${range.replace(/^=/, '')}) or list it in ExactPins with why`,
          );
      }
    }

    // 7. what npm shows and needs
    if (!manifest.description) errors.push(`${node.name}: no description`);
    if (!manifest.keywords?.includes('molstar')) errors.push(`${node.name}: keywords should have molstar`);
    if (manifest.license !== 'MIT') errors.push(`${node.name}: license should be MIT (found ${manifest.license})`);
    const repository = manifest.repository;
    if (!repository || repository.url !== RepositoryUrl || repository.directory !== node.path)
      errors.push(`${node.name}: repository should be { type: git, url: ${RepositoryUrl}, directory: ${node.path} }`);
    if (manifest.engines?.node !== NodeEngine) errors.push(`${node.name}: engines.node should be ${NodeEngine}`);
    if (manifest.publishConfig?.access !== 'public') errors.push(`${node.name}: publishConfig.access should be public`);
    if (manifest.publishConfig?.tag !== tag)
      errors.push(`${node.name}: publishConfig.tag should be ${tag} for ${version}`);
    if (root) {
      for (const file of ['README.md', 'LICENSE'])
        if (!fs.existsSync(path.join(root, node.path, file))) errors.push(`${node.name}: no ${file}`);
    }
  }

  // 8. cycles
  const devCycles = options.devCycles ?? DevCycles;
  const allowed = (edge) => edge.field === 'devDependencies' && !!devCycles[edge.from]?.[edge.to];
  for (const cycle of graph.cycles(DependencyFields, allowed))
    errors.push(`package dependency cycle: ${cycle.join(' -> ')}`);
  return errors;
}
