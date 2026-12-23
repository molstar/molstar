/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { zip } from '@molstar/core/util/zip/zip';
import { describe, expect, it } from 'vitest';
import {
  archiveLimits,
  checkArchive,
  checkBound,
  checkJsonText,
  checkQueryDepth,
  checkRawSize,
  checkSnapshots,
  checkTree,
  IssueBudget,
} from '../bounds.js';
import { DefaultSecurityBounds, type SecurityBounds } from '../default-bounds.js';

// Each bound at its value and one past it (EC-280, EC-287), on bounds made small so the fixtures stay small; the
// defaults are the ones the security spec names.

const small: SecurityBounds = {
  ...DefaultSecurityBounds,
  sessionBytes: 1000,
  treeDepth: 4,
  queryDepth: 3,
  nodes: 5,
  stringBytes: 8,
  snapshots: 2,
  issuesPerNode: 2,
  placesPerCode: 2,
  archiveEntries: 2,
  archiveBytes: 4096,
  archiveEntryBytes: 2048,
  archiveRatio: 20,
  archiveRatioFloor: 64,
};

const bytes = async (entries: Record<string, string | Uint8Array<ArrayBuffer>>) => {
  const enc = new TextEncoder();
  const e: Record<string, Uint8Array<ArrayBuffer>> = {};
  for (const [k, v] of Object.entries(entries)) e[k] = typeof v === 'string' ? enc.encode(v) : v;
  return new Uint8Array(await zip(SyncRuntimeContext, e));
};

describe('the defaults', () => {
  it('are the security spec table', () => {
    expect(DefaultSecurityBounds).toMatchObject({
      sessionBytes: 256 * 1024 * 1024,
      treeDepth: 512,
      queryDepth: 64,
      nodes: 2_000_000,
      stringBytes: 1024 * 1024,
      snapshots: 10_000,
      issuesPerNode: 100,
      placesPerCode: 10,
      archiveEntries: 1000,
      archiveRatio: 200,
      archiveNameLength: 256,
    });
  });
});

describe('F-SEC-3: a bound is refused one past its value, coded', () => {
  it('checkBound: at the bound passes, one past is bound-exceeded naming what, the bound and the size', () => {
    expect(checkBound('nodes', 5, 5)).toBeUndefined();
    const r = checkBound('nodes', 6, 5)!;
    expect(r.code).toBe('struct.security.bound-exceeded');
    expect(r.message).toBe('nodes: 6, more than 5');
  });

  it('EC-287: a session raw bytes, before decoding; a v5 JSON by its own bound', () => {
    expect(checkRawSize(1000, small)).toBeUndefined();
    expect(checkRawSize(new Uint8Array(1001), small)?.message).toBe("a session's size in bytes: 1001, more than 1000");
    expect(checkRawSize(11, small, { what: 'a v5 session', maxBytes: 10 })?.code).toBe(
      'struct.security.bound-exceeded',
    );
  });

  it('EC-287: snapshots in a session', () => {
    expect(checkSnapshots(2, small)).toBeUndefined();
    expect(checkSnapshots(3, small)?.code).toBe('struct.security.bound-exceeded');
  });

  it('EC-287: a query nesting depth', () => {
    expect(checkQueryDepth(3, small)).toBeUndefined();
    expect(checkQueryDepth(4, small)?.message).toContain("a query's nesting depth: 4, more than 3");
  });
});

describe('F-SEC-3: a JSON text is scanned before it is parsed (EC-287)', () => {
  it('its size', () => {
    expect(checkJsonText('"x"'.padEnd(1000, ' '), small)).toBeUndefined();
    expect(checkJsonText('"x"'.padEnd(1001, ' '), small)?.message).toContain('size');
  });

  it('its size in UTF-8 bytes, not characters', () => {
    const text = `"${'é'.repeat(4)}"`.padEnd(998, ' ');
    expect(checkJsonText(text, { ...small, stringBytes: 100 })?.message).toContain('in bytes');
  });

  it('its nesting depth, a 20,000-deep tree refused without recursion', () => {
    expect(checkJsonText('[[[[1]]]]', small)).toBeUndefined();
    expect(checkJsonText('[[[[[1]]]]]', small)?.message).toContain('nesting depth: 5, more than 4');
    const deep = `${'['.repeat(20_000)}${']'.repeat(20_000)}`;
    expect(checkJsonText(deep, DefaultSecurityBounds)?.message).toContain('more than 512');
  });

  it('a bracket inside a string is not nesting; an escaped quote does not end the string', () => {
    expect(checkJsonText('{"a":"[[[[[[[[\\"[[[["}', { ...small, stringBytes: 100 })).toBeUndefined();
  });

  it('its longest string: 8 bytes pass, 9 are refused', () => {
    expect(checkJsonText('{"a":"12345678"}', small)).toBeUndefined();
    expect(checkJsonText('{"a":"123456789"}', small)?.message).toContain('a string in bytes: 9, more than 8');
  });

  it('a v5 session JSON has its own bound', () => {
    const r = checkJsonText('{}'.padEnd(20, ' '), small, { what: 'a v5 session', maxBytes: 10 });
    expect(r?.message).toContain("a v5 session's size");
  });
});

describe('F-SEC-3: a decoded tree (EC-287)', () => {
  it('nodes counted by the children field: 5 pass, 6 are refused', () => {
    const tree = (n: number) => ({ children: Array.from({ length: n - 1 }, () => ({ children: [] })) });
    expect(checkTree(tree(5), small, { children: 'children' })).toBeUndefined();
    expect(checkTree(tree(6), small, { children: 'children' })?.message).toContain("a session's nodes: 6");
  });

  it('depth and strings', () => {
    expect(checkTree({ a: { b: { c: {} } } }, small)).toBeUndefined();
    expect(checkTree({ a: { b: { c: { d: {} } } } }, small)?.message).toContain('nesting depth: 5');
    expect(checkTree({ label: '12345678' }, small)).toBeUndefined();
    expect(checkTree({ label: '123456789' }, small)?.message).toContain('a string in bytes');
  });

  it('a 20,000-deep tree is refused without recursion', () => {
    let deep: object = {};
    for (let i = 0; i < 20_000; i++) deep = { c: deep };
    expect(checkTree(deep, DefaultSecurityBounds)?.code).toBe('struct.security.bound-exceeded');
  });
});

describe('F-SEC-3: archives through core limits (EC-280)', () => {
  it('a session archive takes the held-files budget; a data archive the data entry bound', () => {
    expect(archiveLimits(DefaultSecurityBounds, 'session', 1024 ** 3)).toMatchObject({
      maxBytes: 1024 ** 3,
      maxEntryBytes: 64 * 1024 * 1024,
    });
    expect(archiveLimits(DefaultSecurityBounds, 'data').maxEntryBytes).toBe(1024 ** 3);
  });

  it('within the limits it lists the entries', async () => {
    const r = await checkArchive(SyncRuntimeContext, await bytes({ 'a.json': '{}' }), archiveLimits(small, 'session'));
    expect('listing' in r && Object.keys(r.listing)).toEqual(['a.json']);
  });

  it('EC-280: too many entries, refused before inflating', async () => {
    const r = await checkArchive(
      SyncRuntimeContext,
      await bytes({ a: 'x', b: 'y', c: 'z' }),
      archiveLimits(small, 'session'),
    );
    expect('refused' in r && r.refused.code).toBe('struct.security.bound-exceeded');
  });

  it('EC-280: a zip bomb (ratio past the bound), refused naming the entry', async () => {
    const r = await checkArchive(
      SyncRuntimeContext,
      await bytes({ 'bomb.bin': new Uint8Array(2000) }),
      archiveLimits(small, 'session'),
    );
    expect('refused' in r && r.refused.message).toContain('bomb.bin');
  });

  it('EC-280: path traversal and duplicate names', async () => {
    const cases: Record<string, string>[] = [{ '../evil.json': '{}' }, { 'A.json': '{}', 'a.json': '{}' }];
    for (const entries of cases) {
      const r = await checkArchive(SyncRuntimeContext, await bytes(entries), archiveLimits(small, 'session'));
      expect('refused' in r && r.refused.code).toBe('struct.security.bound-exceeded');
    }
  });
});

describe('F-SEC-3: the issues one open keeps', () => {
  it('100 a node and the first 10 places a code, here 2 and 2; the rest counted', () => {
    const b = new IssueBudget(small);
    expect([1, 2, 3].map(() => b.add({ code: 'c', source: 'n1' }))).toEqual([true, true, false]);
    expect(b.add({ code: 'c', source: 'n2' })).toBe(true);
    expect(b.add({ code: 'c', source: 'n3' })).toBe(false);
    expect(b.add({ code: 'd', source: 'n3' })).toBe(true);
    expect(b.dropped).toBe(2);
  });
});
