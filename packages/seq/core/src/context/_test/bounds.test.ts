/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The context's bounds (_spec/README.md, Context): the spec's bounds a composition sets.

import type { Node } from '@molstar/core/repr/tree';
import { SeqLanguageVersion } from '@molstar/seqx-core/lang';
import { describe, expect, it } from 'vitest';
import { SeqCoreConfig } from '../index.js';
import { createSeqContext } from '../default.js';

describe('the context’s bounds', () => {
  const nest = (n: number): Node => {
    let node: Node = { kind: 'ext:note', id: 'c' };
    for (let i = 1; i < n; i++) node = { kind: 'ext:note', id: 'c', children: [node] };
    return { kind: 'spec', params: { version: SeqLanguageVersion }, children: [node] };
  };

  it('are the defaults, and the composition’s item over them', () => {
    const plain = createSeqContext();
    expect(plain.bounds.maxDepth).toBe(256);
    // the chain is no valid spec: the description's issues are there, the bound's only past it
    const bound = (c: ReturnType<typeof createSeqContext>, n: number) =>
      c
        .check(nest(n))
        .map((i) => i.code)
        .filter((code) => code.startsWith('seq.lang.bound'));
    expect(bound(plain, 256)).toEqual([]);
    expect(bound(plain, 257)).toEqual(['seq.lang.bound.depth']);
    const tight = createSeqContext({ config: [[SeqCoreConfig.bounds, { maxDepth: 3 }]] });
    expect(tight.bounds).toMatchObject({ maxDepth: 3, maxBytes: 64 * 1024 * 1024 });
    expect(bound(tight, 2)).toEqual([]);
    expect(bound(tight, 3)).toEqual([]);
    expect(tight.check(nest(4)).map((i) => i.code)).toEqual(['seq.lang.bound.depth']);
  });

  it('hold for renderSvg: a spec past them is a blank document with the bound’s issue', async () => {
    const tight = createSeqContext({ config: [[SeqCoreConfig.bounds, { maxDepth: 3 }]] });
    const r = await tight.renderSvg(nest(5), { size: { width: 100, height: 40 } });
    expect(r.issues.map((i) => i.code)).toEqual(['seq.lang.bound.depth']);
    expect(r.svg).toContain('<svg');
    expect(r.settled).toBe(true);
  });
});
