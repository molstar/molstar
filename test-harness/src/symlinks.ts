/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Whether this machine lets a test make symbolic links. Windows does only with Developer Mode on or as an
// administrator (`EPERM` otherwise); Linux and macOS always do. A test about links skips without them
// (`it.skipIf(!CanSymlink)`), shown as skipped rather than failing.

import { mkdtempSync, rmSync, symlinkSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

function probe() {
  const dir = mkdtempSync(join(tmpdir(), 'symlink-probe-'));
  try {
    writeFileSync(join(dir, 'target'), '');
    symlinkSync(join(dir, 'target'), join(dir, 'link'));
    return true;
  } catch {
    return false;
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
}

/** Whether symbolic links can be made here, probed once */
export const CanSymlink = probe();
