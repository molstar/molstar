/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { IdPattern } from '@molstar/core/repr/tree';
import { UUID } from '@molstar/core/util/uuid';
import { describe, expect, it } from 'vitest';
import { idToRef, refToId } from '../ref-id.js';

// The ref ↔ id map (plugin › Session › Data): a bijection with no table.
describe('the ref ↔ id map', () => {
  it('a valid id not starting with r_ is its own id; any other ref is escaped under r_', () => {
    expect(refToId('polymer')).toBe('polymer');
    expect(refToId('-=root=-')).toBe('r_-_3d_root_3d_-');
    expect(refToId('r_x')).toBe('r_r_5f_x');
    expect(refToId('a b/c')).toBe('r_a_20_b_2f_c');
    expect(refToId('')).toBe('r_');
  });

  it('two refs that would remap to one id cannot: every engine-like ref maps back, and ids are distinct', () => {
    const refs = [
      ...Array.from({ length: 500 }, () => UUID.create22() as string),
      '-x',
      'r_',
      'r__',
      '_a',
      'a_b',
      'r_a_5f_b',
      'mvs:ref one',
      '😀',
      'ü-ß',
      '\ud800',
    ];
    const ids = refs.map(refToId);
    expect(new Set(ids).size).toBe(new Set(refs).size);
    for (const [i, id] of ids.entries()) {
      expect(id).toMatch(IdPattern);
      expect(idToRef(id)).toBe(refs[i]);
    }
  });

  it('an r_ id another tool wrote that does not decode gives no ref (the open makes a new one)', () => {
    expect(idToRef('r_a_zz_')).toBeUndefined();
    expect(idToRef('r_a_')).toBeUndefined();
    // a kept character escaped is not the canonical spelling
    expect(idToRef('r__61_')).toBeUndefined();
    expect(idToRef('r__05f_')).toBeUndefined();
  });
});
