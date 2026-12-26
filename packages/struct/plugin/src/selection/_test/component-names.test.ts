/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { MinimalStructPluginSpec } from '../../spec-minimal.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { TargetFormat } from '../../commands/menu-formats.js';
import { examplesOf } from '../examples.js';
import { hemeCif, testStructPlugin } from '../../testing.js';
import { isCodedError } from '../../reporting/errors.js';

// A residue by its bare name (plugin › Targets, An address): read where the structure has it and nothing else reads it.

type P = Awaited<ReturnType<typeof testStructPlugin>>;
let p: P | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});
const loaded = async (spec: 'minimal' | 'default') => {
  const { features } = spec === 'minimal' ? MinimalStructPluginSpec() : DefaultStructPluginSpec();
  p = await testStructPlugin({ features, replace: true } as never);
  expect(await p.commands.run('data.load-data', { data: hemeCif(), format: 'mmcif' })).toMatchObject({ ok: true });
  return p.targets;
};
const said = (f: () => unknown) => {
  try {
    f();
  } catch (e) {
    if (isCodedError(e)) return e;
  }
  throw new Error('read');
};

describe('a residue by its bare name', () => {
  it.each(['minimal', 'default'] as const)('is an address where the structure has it (%s)', async (spec) => {
    const targets = await loaded(spec);
    for (const text of ['HEM', 'hem']) expect(targets.read(text)).toEqual({ select: { address: 'HEM' } });
    const hem = targets.resolve('HEM').count;
    expect(hem.residues).toBe(1);
    expect(targets.resolve('HEM, A').count.residues).toBeGreaterThan(1);
    // what is kept reads the same later
    expect(targets.resolve({ select: { address: 'HEM' } }).count).toEqual(hem);
    expect(targets.read('A')).toEqual({ select: { address: 'A' } });
  });

  it('is not one where there is none: what to write, for the reader; how to add a word, for the page', async () => {
    const targets = await loaded('default');
    const e = said(() => targets.read('REA'));
    expect(e.message).toContain('resn REA');
    expect(e.message).not.toMatch(/await|addWords/);
    expect(e.detail).toContain("addWords('page'");
  });

  it.each(['minimal', 'default'] as const)('every example in a hint or an error is read (%s)', async (spec) => {
    const targets = await loaded(spec);
    const texts = [
      TargetFormat.hint!({} as never)!,
      said(() => targets.readInput({} as never)).message,
      said(() => targets.read('REA')).message,
    ];
    const examples = texts.flatMap((t) => [
      ...[...t.matchAll(/\(([A-Z]:[^)]+)\)|'([^'{}]+:[^'{}]+)'|(resn \w+)$/g)].map((m) => m[1] ?? m[2] ?? m[3]),
      ...[...(/write a text, '(.+?)'/.exec(t)?.slice(1) ?? [])],
    ]);
    expect(examples.length).toBeGreaterThanOrEqual(3);
    for (const text of [...examples, ...examplesOf(p!)]) expect(() => targets.read(text), text).not.toThrow();
    expect(examplesOf(p!)).toContain('HEM');
  });

  it('a keyword and a query win', async () => {
    const targets = await loaded('default');
    expect(targets.read('water')).toEqual({ select: { keyword: 'water' } });
    expect(targets.read('resn HEM')).toMatchObject({ select: { query: 'resn HEM' } });
  });
});
