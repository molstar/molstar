/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import assert from 'node:assert/strict';
import { mkdir, mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { test } from 'vitest';
import { packageManifestPaths } from '../manifest-paths.mjs';

test('the manifests of the workspace, not those of a Python environment', async () => {
  const root = await mkdtemp(path.join(tmpdir(), 'molstar manifests '));
  try {
    for (const dir of ['', 'packages/a', '.venv/lib/python/site-packages/x', 'packages/a/.venv/share/y']) {
      await mkdir(path.join(root, dir), { recursive: true });
      await writeFile(path.join(root, dir, 'package.json'), '{}');
    }
    assert.deepEqual(packageManifestPaths(root), ['packages/a']);
  } finally {
    await rm(root, { recursive: true, force: true });
  }
});
