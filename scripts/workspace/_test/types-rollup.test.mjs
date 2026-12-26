/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { rollTypes } from '../types-rollup.mjs';

const rolled = (sources, given = {}) =>
  rollTypes({
    outputs: [{ file: 'out.d.ts', entry: '/index.d.ts' }],
    read: (file) => sources[file.slice(1)],
    resolve: (from, name) => (name.startsWith('.') ? path.posix.join('/', name.replace(/\.js$/, '.d.ts')) : undefined),
    keyOf: (file) => file.slice(1).replace('.d.ts', ''),
    fileOf: (key) => `/${key}.d.ts`,
    ...given,
  });
const roll = (sources, given) => rolled(sources, given).get('out.d.ts').text;

describe('types rolled into one file', () => {
  it('takes what the exports reach, with its comments, and nothing else', () => {
    const text = roll({
      'index.d.ts': `export { make as create } from './a.js';`,
      'a.d.ts': `/** Copyright (c) me */
import type { Options as O } from './b.js';
/** Makes it. */
export declare function make(options: O): void;
export declare const unused: number;`,
      'b.d.ts': `/**
 * Its options.
 */
export interface Options {
    /** How wide. */
    width?: number;
}`,
    });
    expect(text).toBe(`/** Makes it. */
declare function make(options: Options): void;

/**
 * Its options.
 */
interface Options {
  /** How wide. */
  width?: number;
}

export { make as create };
`);
  });

  it('follows import types, a module as a namespace, heritage, typeof and overloads', () => {
    const text = roll({
      'index.d.ts': `import * as N from './b.js';
export declare const a: import('./b.js').B<N.C>;
export interface D extends N.C { e: typeof N.e }
export declare function f(x: 1): 1;
export declare function f(x: 2): 2;`,
      'b.d.ts': `export type B<T> = T[]; export interface C { c: 1 } export declare const e = 2;`,
    });
    expect(text).toContain('export declare const a: B<C>;');
    expect(text).toContain('export interface D extends C { e: typeof e }');
    expect(text).toContain('f(x: 1): 1;\nexport declare function f(x: 2): 2;');
    expect(text).toContain('declare const e = 2;');
  });

  it('tells type parameters, infer, mapped keys and a namespace’s own names from the module’s', () => {
    const text = roll({
      'index.d.ts': `import type { K } from './b.js';
export type A<T> = T extends (infer U)[] ? U : { [P in keyof T]: T[P] };
export declare namespace N { type Q = K; type R = Q; }
export type F = <V>(k: V) => k is V & K;
export type G = (K: string) => K;`,
      'b.d.ts': `export type K = 1;`,
    });
    expect(text).toContain('type K = 1;');
    expect(() => roll({ 'index.d.ts': 'export type A<T> = T extends (infer U)[] ? 1 : U;' })).toThrow(/U.*nowhere/);
  });

  it('ends at a stop, in the words given', () => {
    const stops = {
      'b#Engine': { why: 'the engine', as: '/** Small. */\ninterface Engine { run(): R }', uses: { R: 'b#R' } },
    };
    const sources = {
      'index.d.ts': `import type { Engine } from './b.js'; export declare const e: Engine;`,
      'b.d.ts': `import type { Huge } from 'huge'; export interface Engine { h: Huge } export type R = 1;`,
    };
    const text = roll(sources, { stops });
    expect(text).toContain('/** Small. */\ninterface Engine { run(): R }');
    expect(text).toContain('type R = 1;');
    expect(text).not.toContain('Huge');
    expect(() => roll({ 'index.d.ts': 'export type E = 1;' }, { stops })).toThrow(/b#Engine.*nothing/);
  });

  it('ends at a whole module only by a stop', () => {
    const sources = {
      'index.d.ts': `export declare const f: () => Promise<typeof import("./b.js")>;`,
      'b.d.ts': `export declare const b: 1;`,
    };
    expect(() => roll(sources)).toThrow(/whole module, b/);
    const text = roll(sources, { stops: { b: { why: 'large', as: '{ readonly b: 1 }' } } });
    expect(text).toContain('Promise<{ readonly b: 1 }>');
  });

  it('has a package’s namespace in the words given, and of a type and a value of one name the one asked for', () => {
    const sources = {
      'index.d.ts': `import type { V } from './b.js'; export type A = V;`,
      'b.d.ts': `import * as io from 'io'; export type V = 1; export declare const V: io.Type<V>;`,
    };
    expect(roll(sources)).not.toContain('io.');
    const stops = { io: { why: 'a package', namespace: 'io', as: 'declare namespace io { type Type<T> = T }' } };
    const resolve = (from, name) => (name === 'io' ? 'io' : path.posix.join('/', name.replace(/\.js$/, '.d.ts')));
    const keyOf = (file) => (file === 'io' ? 'io' : file.slice(1).replace('.d.ts', ''));
    const asked = { ...sources, 'index.d.ts': `${sources['index.d.ts']} export { V } from './b.js';` };
    const text = roll(asked, { stops, resolve, keyOf });
    expect(text).toContain('export type V = 1;\nexport declare const V: io.Type<V>;');
    expect(text).toContain('declare namespace io { type Type<T> = T }');
  });

  it('puts what is of another file there, and says what it imports', () => {
    const outputs = rolled(
      {
        'index.d.ts': `export { b } from './b.js'; import type { C } from './b.js'; export declare const a: C;
export interface NoUse { D: 1 }`,
        'b.d.ts': `export interface C { d: D } interface D { e: 1 } export declare function b(): C;`,
      },
      {
        outputs: [
          { file: 'out.d.ts', entry: '/index.d.ts' },
          { file: 'b.d.ts', owns: (id) => id.startsWith('b#'), about: 'All of b: read it to write a b.' },
        ],
      },
    );
    const first = outputs.get('out.d.ts').text;
    expect(first).toContain(`// All of b: read it to write a b.\nimport type { C } from './b.js';`);
    expect(first).toContain(`export { b } from './b.js';`);
    expect(first).not.toContain('interface C');
    expect(outputs.get('b.d.ts').text).toContain('export interface C');
    expect(outputs.get('b.d.ts').text).toMatch(/\ninterface D/);
  });

  it('says what it leaves out: `declare global`, and what an import for its effect adds', () => {
    expect(() => roll({ 'index.d.ts': 'export type A = 1; declare global { interface Window { a: 1 } }' })).toThrow(
      /declare global/,
    );
    expect(() =>
      roll({
        'index.d.ts': `import './side.js'; export type { B } from './b.js';`,
        'b.d.ts': 'export interface B { a: 1 }',
        'side.d.ts': `declare module './b.js' { interface B { x: 1 } } export {};`,
      }),
    ).toThrow(/side.*declare module/);
  });

  it('fails at what it does not understand', () => {
    const bad =
      (index, b = 'export type B = 1;') =>
      () =>
        roll({ 'index.d.ts': index, 'b.d.ts': b });
    expect(bad('export default 1;')).toThrow(/ExportDefaultDeclaration.*index.d.ts:1/);
    expect(bad('declare const a: 1; export = a;')).toThrow(/TSExportAssignment/);
    expect(bad('export type A = Missing;')).toThrow(/Missing.*index.*nowhere/);
    expect(bad(`export { Nope } from './b.js';`)).toThrow(/Nope/);
    expect(bad(`import type { X } from 'elsewhere'; export type A = X;`)).toThrow(/elsewhere/);
    expect(bad(`export type A = import('./b.js').Nope;`)).toThrow(/Nope/);
    expect(bad(`export { B } from './none.js';`)).toThrow(/none/);
    expect(bad(`import * as N from './b.js'; export { N };`)).toThrow(/whole module/);
    expect(bad(`import type { B as C } from './b.js'; interface B { c: C } export type A = B | C;`)).toThrow(
      /two of the name B/,
    );
    expect(
      bad(
        `import type { B } from './b.js'; export type A = B; declare module './b.js' { interface B { x: 1 } }`,
        'export interface B { y: 1 }',
      ),
    ).toThrow(/declare module/);
    expect(bad('type Map = 1; export type A = Map;')).toThrow(/Map.*language/);
  });

  it('renames only what it is told to', () => {
    const text = roll(
      {
        'index.d.ts': `import type { B as C } from './b.js'; interface B { c: C } export type A = B | C;`,
        'b.d.ts': `export type B = 1 | B[];`,
      },
      { renames: { 'b#B': 'Other' } },
    );
    expect(text).toContain('interface B { c: Other }');
    expect(text).toContain('type Other = 1 | Other[];');
    expect(() => roll({ 'index.d.ts': 'export type A = 1;' }, { renames: { 'b#B': 'Other' } })).toThrow(/b#B/);
  });
});
