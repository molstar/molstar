/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { isOtherWorkspace } from './import-graph.mjs';

// `.claude`: Claude Code's worktrees, other checkouts of this repository. `.venv`: a Python environment, whose packages
// are not the workspace's.
// (`.scaffolds`: agents' notes and the evals' apps, no package of the workspace)
const Skipped = new Set([
  '.scaffolds',
  'node_modules',
  '.git',
  '.pnpm-store',
  '.cache',
  'build',
  'lib',
  '.claude',
  '.venv',
]);

/** The folders under `root` (not `root` itself) holding a `package.json`, relative to it with `/`. */
export function packageManifestPaths(root) {
  const results = [];
  const walk = (dir) => {
    for (const ent of fs.readdirSync(dir, { withFileTypes: true })) {
      if (ent.isDirectory() && Skipped.has(ent.name)) continue;
      const abs = path.join(dir, ent.name);
      if (ent.isDirectory() && isOtherWorkspace(abs)) continue;
      if (ent.isDirectory()) walk(abs);
      else if (ent.isFile() && ent.name === 'package.json' && dir !== root)
        results.push(path.relative(root, dir).split(path.sep).join('/'));
    }
  };
  walk(root);
  return results;
}
