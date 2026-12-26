/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { pdbId, shortPdbId } from '../pdb-id.js';

describe('PDB ids', () => {
  it('both forms of an entry are one id; an extended id of its own stays', () => {
    expect(pdbId('1CBS')).toBe('1cbs');
    expect(pdbId('PDB_00001cbs')).toBe('1cbs');
    expect(pdbId('pdb_10021abc')).toBe('pdb_10021abc');
    expect(pdbId('pdb_1000AXYZ')).toBe('pdb_1000axyz');
    for (const no of ['', 'cbs1', '1cbsx', 'P04637', 'pdb_1cbs', 'pdb_000001cbs', 'pdb_0000abcd', 'x1cbs']) {
      expect(pdbId(no), no).toBeUndefined();
    }
  });

  it('shortPdbId keeps the case and whatever is not an extended form of four characters', () => {
    expect(shortPdbId('pdb_00001CBS')).toBe('1CBS');
    for (const id of ['1CBS', 'pdb_1000axyz', 'emd-8004', 'PDBDEV_00000012']) expect(shortPdbId(id)).toBe(id);
  });
});
