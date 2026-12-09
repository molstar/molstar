/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression reader's fixture (sexpr-fixture.test.ts): `node sexpr-fixture.mjs` compares the reader against it,
// `node sexpr-fixture.mjs --update` records it again from the reader as it is (a change of the reader's rules, reviewed
// as one). Runs the fixture's test in the quick and medium lanes, from the repository's root.

import { spawnSync } from 'node:child_process';
import { join, relative } from 'node:path';

const root = join(import.meta.dirname, '../../../../../..');
const test = relative(root, join(import.meta.dirname, 'sexpr-fixture.test.ts'));
const update = process.argv.includes('--update');
const run = spawnSync('pnpm', ['exec', 'vitest', 'run', '--mode', 'pr', test], {
  cwd: root,
  stdio: 'inherit',
  env: { ...process.env, MOLSTAR_SEXPR_FIXTURE_UPDATE: update ? '1' : '0' },
});
process.exit(run.status ?? 1);
