/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { loadPackageGraph, roleOf } from '../package-graph.mjs';
import { checkReleaseRules, distTagOf, InternalRange, NodeEngine, RepositoryUrl } from '../release-rules.mjs';

const version = '6.0.0-dev.1';

/** A manifest that passes rule 7 for a package at `path`. */
function published(name, path, extra = {}) {
  return {
    name,
    version,
    description: name,
    keywords: ['molstar'],
    license: 'MIT',
    repository: { type: 'git', url: RepositoryUrl, directory: path },
    engines: { node: NodeEngine },
    publishConfig: { access: 'public', tag: 'dev' },
    ...extra,
  };
}

/** A graph of the given inventory entries: `[name, kind, manifestExtra, private?]`. */
function graphOf(entries) {
  const packages = entries.map(([name, kind, , isPrivate]) => ({
    name,
    kind,
    path: `p/${name}`,
    private: !!isPrivate,
  }));
  const manifests = new Map(entries.map(([name, , extra]) => [name, published(name, `p/${name}`, extra)]));
  return loadPackageGraph({ inventory: { packages }, readManifest: (pkg) => manifests.get(pkg.name) });
}

const core = ['core', 'library', { dependencies: { rxjs: '^7.8.2' } }];
const plugin = ['plugin', 'library', { dependencies: { core: InternalRange } }];

describe('package graph', () => {
  it('reads roles, edges, closures, paths and layers', () => {
    const graph = graphOf([
      core,
      plugin,
      ['ext', 'extension', { peerDependencies: { plugin: InternalRange }, devDependencies: { plugin: InternalRange } }],
      ['viewer', 'app', { dependencies: { ext: InternalRange, plugin: InternalRange } }],
    ]);
    expect(roleOf('server')).toBe('leaf');
    expect(roleOf('storybook')).toBe('internal');
    expect(graph.nodes.get('ext').role).toBe('extension');
    expect(graph.dependenciesOf('ext')).toEqual(['plugin']);
    expect(graph.dependentsOf('plugin').sort()).toEqual(['ext', 'viewer']);
    expect([...graph.closure(['viewer'])].sort()).toEqual(['core', 'ext', 'plugin', 'viewer']);
    expect(graph.pathBetween('viewer', 'core').map((edge) => edge.to)).toEqual(['plugin', 'core']);
    expect(graph.layers()).toEqual([['core'], ['plugin'], ['ext'], ['viewer']]);
    expect(graph.cycles()).toEqual([]);
  });

  it('finds cycles', () => {
    const graph = graphOf([
      ['a', 'library', { dependencies: { b: InternalRange } }],
      ['b', 'library', { dependencies: { a: InternalRange } }],
    ]);
    expect(graph.cycles()).toEqual([['a', 'b', 'a']]);
  });
});

describe('release rules', () => {
  const check = (graph, options = {}) =>
    checkReleaseRules(graph, { version, catalog: { immutable: '5.1.9', rxjs: '^7.8.2' }, ...options });

  it('passes a well-formed graph', () => {
    const graph = graphOf([
      core,
      plugin,
      ['ext', 'extension', { peerDependencies: { plugin: InternalRange }, devDependencies: { plugin: InternalRange } }],
      ['viewer', 'app', { dependencies: { ext: InternalRange, plugin: InternalRange } }],
    ]);
    expect(check(graph)).toEqual([]);
  });

  it('flags each rule', () => {
    const graph = graphOf([
      ['core', 'library', { version: '6.0.0-dev.0', dependencies: { immutable: 'catalog:' } }],
      ['plugin', 'library', { dependencies: { core: 'workspace:*', hidden: InternalRange } }],
      ['hidden', 'library', {}, true],
      ['ext', 'extension', { dependencies: { plugin: InternalRange } }],
      ['peered', 'extension', { peerDependencies: { core: InternalRange }, devDependencies: { core: InternalRange } }],
      [
        'viewer',
        'app',
        {
          dependencies: { peered: InternalRange },
          publishConfig: { access: 'public', tag: 'latest' },
          keywords: ['protein'],
        },
      ],
    ]);
    const errors = check(graph).join('\n');
    expect(errors).toContain('core: version 6.0.0-dev.0 should be 6.0.0-dev.1');
    expect(errors).toContain('core: dependencies.immutable is the exact version 5.1.9');
    expect(errors).toContain('plugin: dependencies.core must be workspace:^ (found workspace:*)');
    expect(errors).toContain('plugin: dependencies.hidden is private');
    expect(errors).toContain('ext: plugin is a library an extension plugs into');
    expect(errors).toContain('viewer: depends on peered, which takes core as a peer; declare core too');
    expect(errors).toContain('viewer: publishConfig.tag should be dev');
    expect(errors).toContain('viewer: keywords should have molstar');
  });

  it('refuses a dependency cycle of any kind, one closed by a dev dependency too', () => {
    const cyclic = (field) =>
      graphOf([
        ['a', 'library', { [field]: { b: InternalRange } }],
        ['b', 'library', { dependencies: { a: InternalRange } }],
      ]);
    expect(check(cyclic('dependencies'))).toEqual(['package dependency cycle: a -> b -> a']);
    expect(check(cyclic('devDependencies'))).toEqual(['package dependency cycle: a -> b -> a']);
    // one named with its reason, as a dev dependency only
    const devCycles = { a: { b: 'why' } };
    expect(check(cyclic('devDependencies'), { devCycles })).toEqual([]);
    expect(check(cyclic('dependencies'), { devCycles })).toEqual(['package dependency cycle: a -> b -> a']);
  });

  it('leaves optional peers to the dependent', () => {
    const graph = graphOf([
      core,
      ['struct', 'library', { dependencies: { core: InternalRange } }],
      [
        'ext',
        'extension',
        {
          peerDependencies: { core: InternalRange, struct: InternalRange },
          peerDependenciesMeta: { struct: { optional: true } },
          devDependencies: { core: InternalRange, struct: InternalRange },
        },
      ],
      ['viewer', 'app', { dependencies: { core: InternalRange, ext: InternalRange } }],
    ]);
    expect(graph.edgesFrom('ext', ['peerDependencies']).find((edge) => edge.to === 'struct').optional).toBe(true);
    expect(check(graph)).toEqual([]);
  });

  it('takes the dist-tag from the prerelease', () => {
    expect(distTagOf('6.0.0-dev.1')).toBe('dev');
    expect(distTagOf('6.0.0-rc.2')).toBe('rc');
    expect(distTagOf('6.0.0')).toBe('latest');
  });
});
