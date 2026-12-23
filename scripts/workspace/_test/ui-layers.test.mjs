/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { breaches, Doors, importsOf, Layers, wrongWay } from '../ui-layers.mjs';

const area = (a) => `${a}/x.ts`;

describe("the layers of @molstar/ui's sources", () => {
  it('every area imports the areas above it, and none below', () => {
    Layers.forEach((low, i) => {
      for (const high of Layers.slice(i + 1))
        for (const a of low.areas)
          for (const b of high.areas) {
            expect(wrongWay(area(a), area(b)), `${a} -> ${b}`).toBeDefined();
            expect(wrongWay(area(b), area(a)), `${b} -> ${a}`).toBeUndefined();
          }
    });
  });

  it('beside one another only where the table says so', () => {
    expect(wrongWay('dom/x.ts', 'state.ts')).toBeUndefined();
    for (const b of ['log', 'commands'])
      for (const a of ['status', 'history']) expect(wrongWay(area(a), area(b))).toBeUndefined();
    // (one module of an area, named by its path: the fields a command takes, which a form reads and draws)
    expect(wrongWay('forms/x.ts', 'commands/fields.ts')).toBeUndefined();
    expect(wrongWay('forms/x.ts', 'commands/fields/x.ts')).toBeDefined();
    for (const [a, b] of [
      ['commands', 'forms'],
      ['forms', 'commands'],
      ['log', 'status'],
      ['status', 'history'],
      ['shell', 'stage'],
      ['stage', 'shell'],
    ])
      expect(wrongWay(area(a), area(b)), `${a} -> ${b}`).toBeDefined();
  });

  it('a door imports anything and nothing imports it; what composes the layers is not read, nor imported', () => {
    for (const d of Doors) {
      expect(wrongWay(area(d), 'shell/x.ts')).toBeUndefined();
      expect(wrongWay('shell/x.ts', area(d))).toBeDefined();
    }
    expect(wrongWay('dom/_test/x.test.ts', 'shell/x.ts')).toBeUndefined();
    expect(wrongWay('shell/x.ts', 'testing/x.ts')).toBeDefined();
    expect(wrongWay('shell/x.ts', 'shell/_test/x.ts')).toBeDefined();
  });

  it('a folder the table does not name is an error', () => {
    expect(wrongWay('new/x.ts', 'dom/x.ts')).toContain('`new`');
    expect(wrongWay('shell/x.ts', 'new.ts')).toContain('`new`');
  });

  it("the design's table is this one", () => {
    const design = path.join(import.meta.dirname, '../../../.scaffolds/ui/design/independent.md');
    const rows = fs.readFileSync(design, 'utf8').split('### Layers, one way')[1].split('\n### ')[0].split('\n');
    const table = rows
      .filter((r) => r.startsWith('| ') && !r.startsWith('| Layer |'))
      .map((r) => r.split('|').map((c) => c.trim()))
      .map(([, name, areas]) => ({ name, areas: [...areas.matchAll(/`([\w-]+)\/?`/g)].map((m) => m[1]) }));
    expect(table).toEqual(Layers.map(({ name, areas }) => ({ name, areas })));
  });

  it('reads types, `import()`, re-exports and the package by its own name', () => {
    const src = fs.mkdtempSync(path.join(os.tmpdir(), 'ui-layers-'));
    try {
      const write = (file, text) => {
        fs.mkdirSync(path.dirname(path.join(src, file)), { recursive: true });
        fs.writeFileSync(path.join(src, file), text);
      };
      write('shell/a.ts', 'export type A = 1;');
      write('shell/index.ts', 'export {};');
      write('components/type.ts', "import type { A } from '../shell/a.js';");
      write('components/lazy.ts', "export const f = () => import('../shell/a.js');");
      write('components/again.ts', "export * from '../shell/a.js';");
      write('components/named.tsx', "import '@molstar/ui/shell/a'; import '@molstar/ui/shell';");
      write('components/typed.ts', "export type B = import('../shell/a.js').A;");
      write('components/_test/a.test.ts', "import '../../shell/a.js';");
      expect(breaches(importsOf(src)).map((b) => `${b.from} -> ${b.to}`)).toEqual([
        'components/again.ts -> shell/a.ts',
        'components/lazy.ts -> shell/a.ts',
        'components/named.tsx -> shell/a.ts',
        'components/named.tsx -> shell/index.ts',
        'components/type.ts -> shell/a.ts',
        'components/typed.ts -> shell/a.ts',
      ]);
      // what cannot be followed fails, never dropped
      fs.rmSync(path.join(src, 'components'), { recursive: true });
      write('components/gone.ts', "import '../shell/gone.js'; import '@molstar/ui/nowhere';");
      write('components/plain.ts', 'export const f = () => import(`../shell/a.js`);');
      write('components/computed.ts', 'export const f = (n: string) => import(`../shell/${n}.js`);');
      write('components/any.ts', 'export const f = (n: string) => import(n);');
      expect(breaches(importsOf(src)).map((b) => `${b.from} -> ${b.to}: ${b.why.split(' ')[0]}`)).toEqual([
        'components/any.ts -> import(n): an',
        'components/computed.ts -> import(`../shell/${n}.js`): an',
        'components/gone.ts -> ../shell/gone.js: names',
        'components/gone.ts -> @molstar/ui/nowhere: names',
        'components/plain.ts -> shell/a.ts: parts',
      ]);
    } finally {
      fs.rmSync(src, { recursive: true, force: true });
    }
  });
});
