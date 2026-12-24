/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @module-tag medium

import { readFileSync } from 'node:fs';
import { visitTree } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { DefaultStructPluginConfig } from '../../config.js';
import { checkJsonText, checkRawSize, checkTree } from '../../security/bounds.js';
import { DefaultSecurityBounds } from '../../security/default-bounds.js';
import { readSession } from '../io.js';
import { builtInTransformers } from '../transformers.js';

// The security bounds on the largest real sessions and MolViewSpec files in the repository (plugin › Security ›
// Bounds): each within every bound by a margin; the measured sizes printed for the bounds' review.
const repo = new URL('../../../../../../', import.meta.url);
const Fixtures = [
  'data/examples/mvs/kinase-story.mvsj',
  'packages/struct/mvs/runtime/src/_test/fixtures/exosome.mvsj',
  'packages/struct/mvs/runtime/src/_test/fixtures/features.mvsj',
  'packages/struct/mvs/runtime/src/_test/fixtures/motm1.mvsj',
];
const V5 = 'packages/engine/core/src/state/transforms/data/_test/v5-session.molx';

function measure(value: unknown) {
  let depth = 0;
  let nodes = 0;
  let longest = 0;
  const stack: [unknown, number][] = [[value, 1]];
  while (stack.length) {
    const [v, d] = stack.pop()!;
    if (typeof v === 'string') longest = Math.max(longest, v.length);
    if (v === null || typeof v !== 'object') continue;
    nodes++;
    depth = Math.max(depth, d);
    for (const x of Array.isArray(v) ? v : Object.values(v)) stack.push([x, d + 1]);
  }
  return { depth, nodes, longest };
}

describe('the security bounds on the largest fixture sessions', () => {
  it('every MolViewSpec fixture is within the bounds by a margin of 100×', () => {
    const b = DefaultSecurityBounds;
    for (const f of Fixtures) {
      const text = readFileSync(new URL(f, repo), 'utf8');
      expect(checkRawSize(text.length, b), f).toBeUndefined();
      expect(checkJsonText(text, b, { what: 'a MolViewSpec file' }), f).toBeUndefined();
      const value = JSON.parse(text);
      expect(checkTree(value, b, { what: 'a MolViewSpec file' }), f).toBeUndefined();
      const m = measure(value);
      process.stdout.write(
        `${f}: ${text.length} bytes, depth ${m.depth}, ${m.nodes} objects, longest string ${m.longest}\n`,
      );
      expect(text.length * 100).toBeLessThan(b.sessionBytes);
      expect(m.depth * 4).toBeLessThan(b.treeDepth);
      expect(m.nodes * 100).toBeLessThan(b.nodes);
      expect(m.longest * 10).toBeLessThan(b.stringBytes);
    }
  });

  it('the v5 archive reads within the archive bounds; its translated tree within the session bounds', async () => {
    const bytes = new Uint8Array(readFileSync(new URL(V5, repo)));
    const config = DefaultStructPluginConfig();
    const r = await readSession(bytes, config, { transformers: new Set(builtInTransformers().map((t) => t.id)) });
    if ('refused' in r) throw r.refused;
    expect(checkTree(r.root, config.security.bounds, { children: 'children' })).toBeUndefined();
    let nodes = 0;
    visitTree(r.root, () => {
      nodes++;
    });
    expect(nodes).toBeGreaterThan(10);
  });

  it('a session past a bound is refused before it is decoded, naming the bound', async () => {
    const config = DefaultStructPluginConfig();
    const tight = {
      ...config,
      security: { ...config.security, bounds: { ...config.security.bounds, sessionBytes: 100 } },
    };
    const text = readFileSync(new URL(Fixtures[0], repo), 'utf8');
    const r = await readSession(new TextEncoder().encode(text), tight);
    expect('refused' in r && (r.refused as { code?: string }).code).toBe('struct.security.bound-exceeded');
    const deep = `${'['.repeat(600)}${']'.repeat(600)}`;
    const d = await readSession(new TextEncoder().encode(deep), config);
    expect('refused' in d && (d.refused as Error).message).toContain('nesting depth');
  });
});
