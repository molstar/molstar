/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PreloadTag, startBytes, startFiles, withPreloadLinks } from '../start-closure.mjs';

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
      'build/chunks/lazy.js': {
        ...out(10000, { path: 'build/chunks/b.js', kind: 'import-statement' }),
        entryPoint: 'src/lazy.ts',
      },
    },
  };

  it('counts the entry and its static chunks once, not lazy ones', () => {
    expect(startBytes(meta, 'build/index.js')).toBe(1110);
    expect(startBytes(meta, 'build/chunks/lazy.js')).toBe(11100);
  });

  it('counts the lazy chunks the app asks for at every start, the entry first in the list', () => {
    expect(startBytes(meta, 'build/index.js', ['src/lazy.ts'])).toBe(11110);
    const files = startFiles(meta, 'build/index.js', ['src/lazy.ts']);
    expect(files[0]).toBe('build/index.js');
    expect([...files].sort()).toEqual(Object.keys(meta.outputs).sort());
    expect(() => startFiles(meta, 'build/index.js', ['src/gone.ts'])).toThrow(/no chunk of its own/);
  });

  it('links them where the page has the tag, and fails on a page without it', () => {
    expect(withPreloadLinks(`<body>${PreloadTag}</body>`, ['chunks/a$&.js', 'chunks/b.js'])).toBe(
      '<body><link rel="modulepreload" href="./chunks/a$&.js">\n<link rel="modulepreload" href="./chunks/b.js"></body>',
    );
    expect(() => withPreloadLinks('<body></body>', [])).toThrow(/no <!-- __MOLSTAR_PRELOAD__ -->/);
  });

  it('throws on an entry the metafile does not have, instead of counting 0 bytes', () => {
    expect(() => startBytes(meta, 'build/other.js')).toThrow(/no output/);
  });
});
