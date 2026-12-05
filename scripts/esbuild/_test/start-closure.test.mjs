/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { startBytes } from '../start-closure.mjs';

describe('ESM start closure (perf audit 2, 12/B2)', () => {
  const out = (bytes, ...imports) => ({ bytes, imports });
  const meta = {
    outputs: {
      'build/index.js': out(10, { path: 'build/chunks/a.js', kind: 'import-statement' }),
      'build/chunks/a.js': out(
        100,
        { path: 'build/chunks/b.js', kind: 'import-statement' },
        { path: 'build/chunks/lazy.js', kind: 'dynamic-import' },
      ),
      'build/chunks/b.js': out(
        1000,
        { path: 'build/chunks/a.js', kind: 'import-statement' },
        { path: 'crypto', kind: 'import-statement', external: true },
      ),
      'build/chunks/lazy.js': out(10000, { path: 'build/chunks/b.js', kind: 'import-statement' }),
    },
  };

  it('counts the entry and its static chunks once, not lazy ones', () => {
    expect(startBytes(meta, 'build/index.js')).toBe(1110);
    expect(startBytes(meta, 'build/chunks/lazy.js')).toBe(11100);
  });

  it('throws on an entry the metafile does not have, instead of counting 0 bytes', () => {
    expect(() => startBytes(meta, 'build/other.js')).toThrow(/no output/);
  });
});
