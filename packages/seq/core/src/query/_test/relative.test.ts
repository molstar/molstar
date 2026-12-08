/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A relative address (`./a`, `../refs/dbd`) is never read as one from the root by Seq*'s readers of address patterns:
// core's `parseAddress` reads one only where a reader asks for it, and no Seq* reader asks, so every reader that
// rebuilds an address from `segments` refuses it as text that is no address. Its refs (`lang/refs.ts`) and its
// address resolution (`query/address.ts`) are checked by behaviour; the rest by the one rule.

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { address, type Node } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { followRef, refAddresses, refPrefix } from '../../lang/refs.js';
import { resolveAddressIn } from '../address.js';
import { Model, Spec } from './fixture.js';

describe('Seq* reads no relative address from the root', () => {
  it('a relative address does not resolve: repr.tree.address.relative', () => {
    for (const a of ['./refs/dbd', '../refs/dbd', '.', '../data/p53/(range :from 1 :to 9)']) {
      const r = resolveAddressIn(Spec, Model, a);
      expect(r.status, a).toBe('failed');
      expect(r.issues.map((i) => i.code)).toEqual(['repr.tree.address.relative']);
    }
  });

  it('a relative address starts with no ref, and a ref to one follows nowhere', () => {
    expect(refPrefix(Spec, './refs/dbd')).toBeUndefined();
    expect(refPrefix(Spec, '../refs/dbd')).toBeUndefined();
    expect(followRef(Spec, '../refs/dbd')).toEqual({ addresses: ['../refs/dbd'], via: [] });
    const ref: Node = { kind: 'ref', id: 'r', params: { to: address('../refs/dbd') } };
    expect(refAddresses(ref)).toEqual(['../refs/dbd']);
  });

  it('no Seq* source asks parseAddress for relative text', () => {
    const root = fileURLToPath(new URL('../../../../', import.meta.url));
    const sources: string[] = [];
    const walk = (dir: string) => {
      for (const name of readdirSync(dir)) {
        const p = join(dir, name);
        if (name === 'node_modules' || name === '_test' || name === 'lib' || name === 'dist') continue;
        if (statSync(p).isDirectory()) walk(p);
        else if (/\.tsx?$/.test(name)) sources.push(p);
      }
    };
    walk(root);
    expect(sources.length).toBeGreaterThan(100);
    // a call of parseAddress (or parseAddressIn) whose options ask for relative text
    const asks = /parseAddress(?:In)?\([^;]*relative\s*:/;
    const asking = sources.filter((p) => asks.test(readFileSync(p, 'utf8')));
    expect(asking).toEqual([]);
  });
});
