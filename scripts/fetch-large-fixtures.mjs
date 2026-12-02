/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The heavy lane's large fixtures, too big to commit (4V6X is 12 MB): fetched once into `data/large/` (gitignored).
// Tests never reach the network; a heavy test whose fixture is missing skips and names this script.
//
// Usage: node scripts/fetch-large-fixtures.mjs

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const dir = path.join(root, 'data/large');

const Fixtures = [{ file: '4v6x.bcif', url: 'https://models.rcsb.org/4v6x.bcif' }];

fs.mkdirSync(dir, { recursive: true });
for (const { file, url } of Fixtures) {
  const target = path.join(dir, file);
  if (fs.existsSync(target)) {
    console.log(`${file}: present`);
    continue;
  }
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${file}: ${res.status} from ${url}`);
  fs.writeFileSync(target, Buffer.from(await res.arrayBuffer()));
  console.log(`${file}: ${fs.statSync(target).size} bytes`);
}
