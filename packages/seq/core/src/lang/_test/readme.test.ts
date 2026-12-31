/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { expect, it } from 'vitest';

const text = (path: string) => readFileSync(new URL(path, import.meta.url), 'utf8');

it("the README's example is the file that is type-checked and run here, and all of it is drawn", async () => {
  const [, shown] = /```ts\n([\s\S]*?)```/.exec(text('../../../README.md'))!;
  const file = text('./readme-example.ts');
  expect(shown).toBe(file.slice(file.indexOf('import ')));
  const { svg, issues } = await import('./readme-example.js');
  expect(issues).toEqual([]);
  for (const said of ['Alpha', 'Beta', 'Helices', 'Sickle cell']) expect(svg).toContain(said);
  // the one residue that differs
  expect(svg.split('#f28e2b').length - 1).toBe(1);
});
