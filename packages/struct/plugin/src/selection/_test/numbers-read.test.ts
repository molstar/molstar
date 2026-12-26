/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A typed range says which numbers it was read in, and how to say the other, where a residue of its chain has two
// (plugin › Targets › Resolution, Numbering): 1TUP's chain A is numbered from 94 by its author and is the file's C.

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { TargetFormat } from '../../commands/menu-formats.js';
import { DefaultStructPluginSpec } from '../../default.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { numberedCif, Swapped } from './numbered.js';

let p: StructPlugin;
beforeAll(async () => {
  p = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
  const bytes = new Uint8Array(readFileSync(new URL('../../../../../../data/examples/1tup.bcif', import.meta.url)));
  const r = await p.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
});
afterAll(() => p.dispose());

const select = async (target: string) => (await p.commands.run('selection.set', { target })).message;

it('the answer: the author’s, and the same digits in the file’s, by the file’s chain', async () => {
  expect(await select('A:100-102')).toMatch(
    /^\d+ atoms selected, by author numbers, chain A \[C in the file\] \(label:C:100-102 reads sequence numbers\)$/,
  );
  expect(await select('label:C:11')).toMatch(
    /^\d+ atoms selected, by sequence numbers, chain C \[A by the author\] \(A:11 reads author numbers\)$/,
  );
  expect((await p.commands.run('focus.set', { target: 'A:104' })).message).toBe(
    'Focused, by author numbers, chain A [C in the file] (label:C:104 reads sequence numbers)',
  );
});

it('nothing there: the numbers of the ruler typed as the author’s are told so', async () => {
  expect(await select('A:11-20')).toBe(
    "'A:11-20' selects nothing in the structure, by author numbers, chain A [C in the file] (label:C:11-20 reads sequence numbers)",
  );
  expect(TargetFormat.check('A:11-20', p.commands.context.value)).toMatchObject({
    ok: false,
    hint: 'Searched the current structures. Read as author numbers, chain A [C in the file] (label:C:11-20 reads sequence numbers).',
  });
});

it('the field: a row each reading, with what it selects', () => {
  const rows = TargetFormat.complete('A:100-102', p.commands.context.value);
  expect(rows.slice(0, 2)).toEqual([
    {
      value: 'A:100-102',
      label: 'A:100-102',
      detail: expect.stringMatching(/^author numbers, chain A \[C in the file\] · 3 residues · \d+ atoms$/),
    },
    {
      value: 'label:C:100-102',
      label: 'label:C:100-102',
      detail: expect.stringMatching(/^sequence numbers · 3 residues · \d+ atoms$/),
    },
  ]);
  // only the file's has it: the one row that selects something
  expect(TargetFormat.complete('A:11-20', p.commands.context.value)[0].value).toBe('label:C:11-20');
});

it('a chain alone whose letter is another’s in the file: which was taken, and the other reading', async () => {
  expect(await select('A')).toMatch(
    /^\d+ atoms selected, chain A \[C in the file\] \(label:A reads the file’s chain ids\)$/,
  );
});

it('nothing is said where there is nothing to tell apart: a keyword, one number a residue', async () => {
  expect(await select('protein')).toMatch(/^\d+ atoms selected$/);
  const bytes = new Uint8Array(
    readFileSync(new URL('../../../../../../data/examples/1cbs_full.bcif', import.meta.url)),
  );
  const r = await p.commands.run('data.load-files', { files: [{ name: '1cbs_full.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  expect(await select(`@${r.value.structures[0]}: A:5-9`)).toMatch(/^\d+ atoms selected$/);
});

describe('two chains with each other’s letter, numbered alike', () => {
  let q: StructPlugin;
  beforeAll(async () => {
    q = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
    const shifted = { label: 'C', residues: 12, number: (i: number) => i + 99 };
    const r = await q.commands.run('data.load-data', {
      data: numberedCif({ chains: [...Swapped, shifted, { label: 'D', auth: 'E', residues: 12 }] }),
      format: 'mmcif',
    });
    if (!r.ok) throw new Error(r.message);
    await q.settle();
  });
  afterAll(() => q.dispose());
  const say = async (target: string) => (await q.commands.run('selection.set', { target })).message;

  it('the chain taken, and the letter’s other reading', async () => {
    expect(await say('A:3')).toBe('3 atoms selected, chain A [B in the file] (label:A:3 reads the file’s chain ids)');
    expect(await say('label:A:3')).toBe(
      '3 atoms selected, chain A [B by the author] (A:3 reads the author’s chain ids)',
    );
    expect(TargetFormat.complete('A:3', q.commands.context.value).slice(0, 2)).toEqual([
      { value: 'A:3', label: 'A:3', detail: 'chain A [B in the file] · 1 residue · 3 atoms' },
      { value: 'label:A:3', label: 'label:A:3', detail: 'the file’s chain ids · 1 residue · 3 atoms' },
    ]);
  });

  it('a range as a row shows it, its long dash', async () => {
    expect(await say('B:3–5')).toMatch(/^9 atoms selected/);
  });

  it('a letter of the one numbering only: what the other would select', async () => {
    expect(await say('D:3')).toBe(
      "'D:3' selects nothing in the structure, by the author’s chain ids (label:D:3 selects 3 atoms, by the file’s chain ids)",
    );
    expect(await say('label:E:3')).toMatch(
      /, by the file’s chain ids \(E:3 selects 3 atoms, by the author’s chain ids\)$/,
    );
    expect(await say('D:33')).toMatch(/selects nothing in the structure$/);
    expect(TargetFormat.complete('D:3', q.commands.context.value)[0]).toMatchObject({ value: 'label:D:3' });
  });

  it('beside a chain with two numbers a residue: each by its own other id', async () => {
    expect(await say('C:100-102, A:3')).toBe(
      '12 atoms selected, by author numbers, chain A [B in the file] (label:C:100-102, B:3 reads sequence numbers)',
    );
  });
});
