/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdtempSync, rmSync, symlinkSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

// What the machine running the tests can do, for a test that needs it (`it.skipIf(!canSymlink())`): the tests run on
// Linux, macOS and Windows alike.

let symlinks: boolean | undefined;

/**
 * Can this process make a symbolic link? Windows refuses one (EPERM) without Developer Mode or an administrator; a
 * test about links skips there instead of failing. Probed once, in a temporary folder.
 */
export function canSymlink(): boolean {
  if (symlinks !== undefined) return symlinks;
  const dir = mkdtempSync(join(tmpdir(), 'molstar-symlink-'));
  try {
    writeFileSync(join(dir, 'target'), '');
    symlinkSync(join(dir, 'target'), join(dir, 'link'));
    symlinks = true;
  } catch {
    symlinks = false;
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
  return symlinks;
}
