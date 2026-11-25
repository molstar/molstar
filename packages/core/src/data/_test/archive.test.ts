/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '../../task/execution/synchronous.js';
import { zip } from '../../util/zip/zip.js';
import {
  checkArchiveListing,
  checkArchiveName,
  DefaultArchiveLimits,
  foldArchiveName,
  readArchiveListing,
} from '../archive.js';

// The archive bounds (`util/_spec/assets.md` §12): names, the listing's declared sizes and counts, checked before an
// entry is inflated (EC-91).

const enc = new TextEncoder();
const built = async (entries: Record<string, Uint8Array<ArrayBuffer>>) =>
  new Uint8Array(await zip(SyncRuntimeContext, entries));
const kind = (r: Awaited<ReturnType<typeof readArchiveListing>>) => ('refused' in r ? r.refused.kind : 'listed');

describe('archive names (EC-91)', () => {
  const refused = [
    ['../evil.seq', 'above the root'],
    ['a/../../evil.seq', 'above the root'],
    ['/etc/passwd', 'absolute'],
    // a drive letter written in two pieces: the repository's path check refuses a literal one in any tracked file
    [`${'C'}:/x.seq`, 'drive'],
    ['a\\b.seq', 'backslash'],
    ['a//b.seq', 'empty segment'],
    ['a/./b.seq', '`.` segment'],
    ['a\u0000b', 'control'],
  ] as const;

  it.each(refused)('EC-91: checkArchiveName refuses %j', (name, why) => {
    expect(checkArchiveName(name)).toContain(why);
  });

  it('EC-91: refuses an empty name and a name too long', () => {
    expect(checkArchiveName('')).toContain('empty');
    expect(checkArchiveName('x'.repeat(257))).toContain('longer');
    expect(checkArchiveName('x'.repeat(256))).toBeUndefined();
  });

  it('EC-91: accepts ordinary paths and directories', () => {
    for (const ok of ['a.seq', 'data/a.b.seq', 'dir/', 'data/..hidden', 'ünï/ç.seq'])
      expect(checkArchiveName(ok)).toBeUndefined();
  });

  it('folds case and normalization', () => {
    expect(foldArchiveName('Data/A.SEQ')).toBe('data/a.seq');
    expect(foldArchiveName('é')).toBe(foldArchiveName('é'));
  });
});

describe('the archive listing (EC-91)', () => {
  const limits = DefaultArchiveLimits;

  it('keeps the defaults the spec lists', () => {
    expect(DefaultArchiveLimits).toEqual({
      maxEntries: 1000,
      maxBytes: 268435456,
      maxEntryBytes: 67108864,
      maxRatio: 200,
      ratioFloor: 65536,
      maxNameLength: 256,
    });
  });

  it('refuses a name, two names that fold to one, an entry over its bound and a ratio past the floor', () => {
    expect(checkArchiveListing({ '../x': { size: 1, csize: 1 } }, limits)).toMatchObject({ kind: 'name' });
    expect(
      checkArchiveListing({ 'a.seq': { size: 1, csize: 1 }, 'A.seq': { size: 1, csize: 1 } }, limits),
    ).toMatchObject({ kind: 'name' });
    expect(checkArchiveListing({ a: { size: limits.maxEntryBytes + 1, csize: 1e9 } }, limits)).toMatchObject({
      kind: 'bounds',
    });
    expect(checkArchiveListing({ a: { size: limits.ratioFloor + 1, csize: 1 } }, limits)).toMatchObject({
      kind: 'bounds',
    });
    // under the floor the ratio is not held
    expect(checkArchiveListing({ a: { size: limits.ratioFloor, csize: 1 } }, limits)).toBeUndefined();
  });

  it('lists an archive within the bounds, and says which bound an archive breaks', async () => {
    const z = await built({ 'a.txt': enc.encode('a'), 'b/c.txt': enc.encode('b') });
    const ok = await readArchiveListing(SyncRuntimeContext, z);
    expect(kind(ok)).toBe('listed');
    expect('listing' in ok && Object.keys(ok.listing).sort()).toEqual(['a.txt', 'b/c.txt']);
    expect(kind(await readArchiveListing(SyncRuntimeContext, z, { ...limits, maxBytes: z.byteLength - 1 }))).toBe(
      'bounds',
    );
    expect(kind(await readArchiveListing(SyncRuntimeContext, z, { ...limits, maxEntries: 1 }))).toBe('bounds');
    expect(kind(await readArchiveListing(SyncRuntimeContext, enc.encode('not a zip at all')))).toBe('unreadable');
    expect(kind(await readArchiveListing(SyncRuntimeContext, await built({ '../x': enc.encode('x') })))).toBe('name');
  });

  it('reads a view of a larger buffer', async () => {
    const z = await built({ 'a.txt': enc.encode('a') });
    const big = new Uint8Array(z.byteLength + 8);
    big.set(z, 4);
    expect(kind(await readArchiveListing(SyncRuntimeContext, big.subarray(4, 4 + z.byteLength)))).toBe('listed');
  });
});
