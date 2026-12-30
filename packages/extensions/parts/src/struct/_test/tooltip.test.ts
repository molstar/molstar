/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it, vi } from 'vitest';
import type { Tooltip } from '@molstar/struct-plugin/mvs';
import { atomRows, residueRows } from '@molstar/struct-plugin/extension';
import { Parts, show, structure, tooltip, translate } from '../index.js';
import { documentOf } from '../scene/to-mvs.js';
import { Page } from './page.js';

// What the pointer finds: a text at a place is the document's, a function is the page's (`_spec` §6).

const crn = 'https://files.test/crn.cif';
const cartoon = show('cartoon', 'polymer');

it('a text at a place is a node of the document, one that is not there an issue', async () => {
  const p = await Page.open();
  await p.shown(structure(crn, cartoon, tooltip('The fifth', { residue: 5 })));
  expect(p.nodes('tooltip').map((n) => n.params)).toEqual([{ text: 'The fifth' }]);
  await p.plugin.commands.run('hover.set', { target: { residue: 5 } });
  expect(p.plugin.models.hover.current.value?.label).toContain('The fifth');
  const { ok, issues } = await p.show(structure(crn, cartoon, tooltip('None', { residue: 500 })));
  expect(ok).toBe(false);
  expect(issues[0].message).toMatch(/^tooltip\(/);
  await p.close();
}, 60_000);

it('a function is told to the mount, the last one counts, and is taken back with its part', async () => {
  const p = await Page.open();
  const told: (Tooltip | undefined)[] = [];
  const scene = Parts.open({ plugin: async () => p.plugin, origin: 'host', tooltip: (how) => void told.push(how) });
  const say = vi.fn(() => 'mine');
  await scene.show([structure(crn, cartoon), tooltip(false), tooltip(say)], {});
  expect(documentOf(p.plugin).lost.join()).toContain('tooltip');
  await scene.show([structure(crn, cartoon), tooltip(false)], {});
  await scene.show([structure(crn, cartoon)], {});
  expect(told).toEqual([say, false, undefined]);
  await p.close();
}, 60_000);

it('what is written wrong says the line to write', () => {
  const t = tooltip as (...args: unknown[]) => unknown;
  expect(() => t('Text')).toThrow(/A tooltip of what\? tooltip\('/);
  expect(() => t(() => 'x', 'ligand')).toThrow(/whole picture/);
  expect(() => t({ residue: 5 }, 'x')).toThrow(/is no text/);
});

it('rows of what is shown: in the words of the page, where a structure lies in the picture', async () => {
  const p = await Page.open();
  await p.shown(structure('1cbs', cartoon, show('sticks', 'ligand')));
  const ligand = residueRows(p.plugin, 'ligand');
  expect(ligand).toEqual([expect.objectContaining({ name: 'REA', kind: 'ligand', atoms: 22 })]);
  expect(residueRows(p.plugin, 'water').every((r) => r.kind === 'water')).toBe(true);
  const [before] = atomRows(p.plugin, 'resi 111 and name CA');
  await p.shown(structure('1cbs', cartoon, translate([10, 0, 0])));
  const [after] = atomRows(p.plugin, 'resi 111 and name CA');
  expect(after.position[0] - before.position[0]).toBeCloseTo(10, 3);
  // (a row's place, in a part)
  await p.shown(structure('1cbs', cartoon, tooltip('Here', ligand[0].at)));
  await p.close();
}, 60_000);
