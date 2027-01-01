/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { expect, it } from 'vitest';
import { staleOutputs } from '../stale-outputs.mjs';

it('names the outputs of a source that is gone, and nothing else', () => {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'stale-'));
  const write = (...files) => {
    for (const f of files) {
      fs.mkdirSync(path.dirname(path.join(dir, f)), { recursive: true });
      fs.writeFileSync(path.join(dir, f), '');
    }
  };
  try {
    expect(staleOutputs(dir)).toEqual([]);
    write('src/a.ts', 'src/b/view.tsx', 'src/c.js', 'src/d.d.ts');
    write('lib/a.js', 'lib/a.d.ts', 'lib/a.d.ts.map', 'lib/b/view.js', 'lib/c.js', 'lib/d.d.ts');
    write('lib/style.css', 'lib/data.json', 'lib/x.tsbuildinfo');
    expect(staleOutputs(dir)).toEqual([]);
    write('lib/b/gone.js', 'lib/b/gone.d.ts', 'lib/b/gone.d.ts.map');
    expect(staleOutputs(dir).map((f) => path.relative(dir, f).replaceAll(path.sep, '/'))).toEqual([
      'lib/b/gone.d.ts',
      'lib/b/gone.d.ts.map',
      'lib/b/gone.js',
    ]);
  } finally {
    fs.rmSync(dir, { recursive: true });
  }
});
