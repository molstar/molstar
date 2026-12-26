/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment jsdom

import { afterAll, describe, expect, it } from 'vitest';
import { importWords, setImportWords } from '@molstar/struct-plugin';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { scriptWords } from '../import-words.js';
import * as molstar from '../index.js';
import { joinGlobal } from '../join-global.js';

afterAll(() => setImportWords());

describe('molstar', () => {
  it('has what a page says a scene with, and makes a flavor of its own', () => {
    for (const name of ['mount', 'structure', 'show', 'color', 'label', 'superpose', 'definePart', 'createMVSBuilder'])
      expect(molstar).toHaveProperty(name);
    expect(typeof molstar.createMount([molstar.Parts, molstar.MolViewSpec])).toBe('function');
    expect(molstar.version).toBe(
      JSON.parse(readFileSync(join(import.meta.dirname, '../../package.json'), 'utf8')).version,
    );
  });

  it('has the features and the panels its hints name, once asked for', async () => {
    expect(await molstar.features()).toHaveProperty('Move');
    expect(await molstar.panels()).toHaveProperty('createStructUi');
  });

  it('a hint says how a page of this file gets it, never an import it cannot make', () => {
    const wrong = () => molstar.createMount([molstar.Parts], { features: ['Move'] as never });
    expect(wrong).toThrow('const { Move } = await features()');
    expect(wrong).not.toThrow("from '@molstar/");
    expect(scriptWords('Move', '@molstar/struct-plugin/default')).toBe('const { Move } = await molstar.features()');
    expect(scriptWords('createStructUi', '@molstar/struct-viewer/ui')).toContain('molstar-view.js');
    expect(importWords('Anvil', '@molstar/anvil-extension/struct-plugin')).toContain(
      'npm install @molstar/anvil-extension',
    );
  });
});

describe('the global', () => {
  it('a name of the other script says which file has it, until that script is there', () => {
    const scope: { molstar?: any } = {};
    joinGlobal({ mount: 1 }, scope);
    expect(() => scope.molstar.Viewer.create('app')).toThrow('build/viewer/molstar.js');
    expect(() => new scope.molstar.Viewer('app')).toThrow('build/viewer/molstar.js');
    expect(() => scope.molstar.createView('app')).toThrow('molstar.mount');
    expect(() => scope.molstar.panels()).toThrow('molstar-view.js');
    joinGlobal({ Viewer: 2 }, scope);
    expect(scope.molstar).toMatchObject({ mount: 1, Viewer: 2 });
  });

  it('an element with the id `molstar` is the page’s: the names are in an object of our own', () => {
    // (as `window` has it: by its prototype, no property of its own)
    const element = document.createElement('div');
    const scope: { molstar?: any } = Object.create({ molstar: element });
    joinGlobal({ focus: 1 }, scope);
    expect(scope.molstar).not.toBe(element);
    expect(scope.molstar.focus).toBe(1);
    expect(Object.keys(element)).toEqual([]);
    joinGlobal({ mount: 2 }, scope);
    expect(scope.molstar).toMatchObject({ focus: 1, mount: 2 });
  });

  it('5.x’s object names say which file has them, whatever is read of them', () => {
    const scope: { molstar?: any } = {};
    joinGlobal({ mount: 1 }, scope);
    expect(() => scope.molstar.PluginExtensions.mvs.loadMVS()).toThrow('build/viewer/molstar.js');
    expect(() => scope.molstar.lib.plugin).toThrow('build/viewer/molstar.js');
    expect(() => scope.molstar.createViewer('app')).toThrow('molstar.mount');
    // (a page that asks whether they are there, and a debugger that prints the object, throw nothing)
    expect(!!scope.molstar?.lib).toBe(true);
    expect(String(Object.keys(scope.molstar))).toContain('PluginExtensions');
    joinGlobal({ lib: { plugin: 3 } }, scope);
    expect(scope.molstar.lib.plugin).toBe(3);
  });

  it('what the classic viewer’s script put there stays', () => {
    const scope = { molstar: { Viewer: 1, version: 'theirs' } as any };
    joinGlobal({ mount: 2, version: 'ours' }, scope);
    expect(scope.molstar).toMatchObject({ Viewer: 1, version: 'theirs', mount: 2 });
  });
});

describe('the readme', () => {
  it('names this version, exactly, in every address', () => {
    const text = readFileSync(join(import.meta.dirname, '../../README.md'), 'utf8');
    const named = [...text.matchAll(/npm\/molstar@([^/]+)\//g)].map((m) => m[1]);
    expect(named.length).toBeGreaterThan(1);
    expect(new Set(named)).toEqual(new Set([molstar.version]));
  });
});

describe('the lines people copy', () => {
  // `readme-lines.ts` is type-checked (`pnpm -C distributions/molstar run typecheck:test`): each line is in it as it is
  const bare = (code: string) =>
    code
      .replace(/^\s*\/\/.*$/gm, '')
      .replace(/import (\{[^}]*\}) from '[^']*';?/g, '')
      .replace(/,(?=\s*\))|[\s;]/g, '');
  const read = (path: string) => readFileSync(join(import.meta.dirname, path), 'utf8');
  const checked = bare(read('readme-lines.ts'));
  const docs = '../../../../apps/docs/src/content/docs/v6';
  const lines = [
    ...['../../README.md', `${docs}/start/installation.md`].flatMap((f) =>
      [...read(f).matchAll(/<script type="module">([\s\S]*?)<\/script>/g)].map((m) => m[1]),
    ),
    ...[...read(`${docs}/viewers/seq.md`).matchAll(/```ts\n([\s\S]*?)```/g)]
      .map((m) => m[1])
      .filter((t) => t.includes("from 'molstar'")),
    // (a name alone, `mountSequence()`, or a line with an … is not one to copy)
    ...[...read('../../README.md').matchAll(/`((?:const \{|view\.update|createMount\(|mountSequence\()[^`]*)`/g)]
      .map((m) => m[1])
      .filter((l) => !/^\w+\(\)$|: \[…\]/.test(l)),
  ];
  it('are each type-checked', () => {
    expect(lines.length).toBeGreaterThan(7);
    expect(lines.filter((l) => !checked.includes(bare(l)))).toEqual([]);
  });
});

describe('molstar/lib of 5.x', () => {
  it('says where it went', () => {
    const { exports, files } = JSON.parse(readFileSync(join(import.meta.dirname, '../../package.json'), 'utf8'));
    expect(files).toContain(exports['./lib/*'].slice(2));
    expect(readFileSync(join(import.meta.dirname, '../..', exports['./lib/*']), 'utf8')).toContain('molstar@^5');
  });
});
