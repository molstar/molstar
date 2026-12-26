/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's lens (plugin › Sequence, Lens) with no DOM: what the built-in tracks say on 1TUP (three protein chains
// numbered by their author from 94, two DNA strands, a zinc), in the hover label's words; its command the view's.

import { readFileSync } from 'node:fs';
import type { TrackReading } from '@molstar/seq-viewer/headless';
import { afterAll, beforeAll, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { Sequence } from '../index.js';

let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL('../../../../../../../data/examples/1tup.bcif', import.meta.url)));
  const r = await p.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  await p.commands.run('sequence.show', { structure: (r.value as LoadResult).structures[0] });
  await p.settle();
});
afterAll(async () => {
  await p?.dispose();
});

const say = (track: string, r: Partial<TrackReading>) =>
  p.models.sequence.cells![track]({ track, type: track, system: '', position: 0, number: '', ...r });
/** The unit of a chain, as the band describes it. */
const unit = (chain: string) => {
  const s = p.models.sequence.current!.view.resolved.value!.sections[0];
  return s.blocks!.find((b) => b.label === chain)!.axis.system;
};

it('says a residue by its author’s number, its name and its class', () => {
  const at = { system: unit('C'), position: 10, number: '11' };
  expect(say('ruler', at)).toEqual({ text: '104', note: 'author · 11 sequence' });
  expect(say('letters', { ...at, letter: 'Q' })).toEqual({ text: 'GLN', note: 'polar' });
  // a base by its ring
  expect(say('letters', { system: unit('A'), position: 1, letter: 'T' })).toEqual({ text: 'DT', note: 'pyrimidine' });
});

it('says a residue not modeled so: no author’s number, no name', () => {
  const at = { system: unit('C'), position: 218, number: '219' };
  expect(say('ruler', at)).toEqual({ text: '219', note: 'sequence' });
  expect(say('letters', { ...at, letter: 'L' })).toEqual({ text: 'L', note: 'not modeled' });
  expect(say('secondary', at)).toBeUndefined();
});

it('says the helix or the strand and where it runs', () => {
  const at = { system: unit('C'), position: 10 };
  const item = { key: 0, label: '0', start: 8, end: 13, kind: 'strand' };
  expect(say('secondary', { ...at, item })).toEqual({ text: 'Strand', note: '9–13' });
  expect(say('secondary', at)).toBe('Coil');
});

it('leaves a system it does not know to what Seq* reads', () => {
  expect(say('ruler', { system: 'other', number: '7' })).toBe('7');
  expect(say('letters', { system: 'other', letter: 'A' })).toBe('A');
});

it('says where it is as its strip is named and its ruler counts, of what is modeled in it', () => {
  const where = p.models.sequence.where!;
  const system = unit('C');
  expect(where({ system, start: 10, end: 41 })).toBe('C 11–41');
  expect(where({ system, start: 10, end: 11 })).toBe('C 11');
  // past the last residue modeled
  expect(where({ system, start: 190, end: 219 })).toMatch(/^C 191–\d+$/);
  expect(where({ system, start: 215, end: 219 })).toBeUndefined();
  expect(where({ system: 'other', start: 0, end: 5 })).toBeUndefined();
});

it('sequence.set-numbering: the ruler, where the lens is and a strand’s range by the author’s numbers; a value names both', async () => {
  const s = p.models.sequence;
  const viewer = s.current!;
  const steps = p.models.history.steps.value.length;
  expect(s.numbering.value).toBe('label');
  expect(viewer.rulerNumbering.value).toBeUndefined();
  const r = await p.commands.run('sequence.set-numbering', { numbering: 'auth' });
  expect(r.message).toBe("The ruler shows the author's numbers");
  expect(viewer.rulerNumbering.value).toBe('author');
  const at = { system: unit('C'), position: 10, number: '104' };
  expect(s.where!({ system: at.system, start: 10, end: 41 })).toBe('A 104–134');
  const item = { key: 0, label: '0', start: 8, end: 13, kind: 'strand' };
  expect(say('secondary', { ...at, item })).toEqual({ text: 'Strand', note: '102–106' });
  // its last residue not modeled: no author's number, no range half said
  expect(say('secondary', { ...at, item: { ...item, end: 219 } })).toEqual({ text: 'Strand', note: undefined });
  expect(say('ruler', at)).toEqual({ text: '104', note: 'author · 11 sequence' });
  expect(say('ruler', { ...at, position: 218, number: '219' })).toEqual({ text: '219', note: 'sequence' });
  // the view's: no step, and again nothing
  expect(p.models.history.steps.value.length).toBe(steps);
  expect((await p.commands.run('sequence.set-numbering', { numbering: 'auth' })).result?.changed).toBe(false);
  await p.commands.run('sequence.set-numbering', { numbering: 'label' });
  expect(viewer.rulerNumbering.value).toBeUndefined();
});

it('sequence.set-lens changes what it names', async () => {
  const { lens } = p.models.sequence;
  expect(lens.value).toEqual({ on: true, place: 'pointer', positions: 'auto', values: true });
  await p.commands.run('sequence.set-lens', { positions: 61, values: false });
  expect(lens.value).toEqual({ on: true, place: 'pointer', positions: 61, values: false });
  expect((await p.commands.run('sequence.set-lens', { positions: 4 })).ok).toBe(false);
  expect((await p.commands.run('sequence.set-lens', { positions: 61 })).result?.changed).toBe(false);
});
