/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's model over the default plugin and two copies of 1CBS, headless (viewer › Selection › Panel, Superpose): what each
// structure contributes by method (a chain or a ligand picked, the selection, the atom picks paired in order), the
// reasons, and the command each Apply runs.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { SelectionPanelModel } from '../views/selection/selection-model.js';
import { defaultPlugin, fakeFont, load1cbs } from './fixture.js';

let plugin: StructPlugin;
const runs: { id: string; args: Record<string, unknown> }[] = [];
const run = (id: string, args: object = {}, options?: { gesture?: string }): Promise<StructResult> => {
  runs.push({ id, args: args as Record<string, unknown> });
  return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(
    id,
    args,
    { origin: 'person', ...options },
  );
};
let model: SelectionPanelModel;
let sup: Awaited<ReturnType<SelectionPanelModel['superposeSection']>>;
let a: string;
let b: string;
let realFont: () => void;

beforeAll(async () => {
  realFont = fakeFont();
  plugin = await defaultPlugin();
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  for (let i = 0; i < 2; i++)
    await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true } as never, { origin: 'host' });
  await plugin.settle();
  [a, b] = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
  model = new SelectionPanelModel({ plugin, run });
  sup = await model.superposeSection();
});
afterAll(async () => {
  await model.dispose();
  await plugin.dispose();
  realFont();
});
afterEach(async () => {
  runs.length = 0;
  await plugin.api.superposition.remove({});
  await plugin.api.structure.transform({ structure: b, matrix: Mat4.identity() as never });
  await plugin.api.selection.clear();
  sup.reference.set(undefined);
  // the picks are kept per kind: each reset
  for (const method of ['by-chains', 'by-ligands'] as const) {
    sup.method.set(method);
    for (const ref of [a, b]) sup.choose(ref, 'auto');
  }
  sup.method.set('by-chains');
  sup.watch(false);
});

/** The structures' chains and ligands read: the Entities rows are made lazily, off the frame. */
async function open() {
  sup.watch(true);
  await plugin.settle();
  flush();
}
const row = (ref: string) => sup.rows.value.find((r) => r.ref === ref)!;
const pick = (ref: string, address: string) => ({ structures: [ref], select: { address } });

describe('by chains (v5: a chain per structure)', () => {
  it('lists each structure’s polymer chains, the selection first and Leave out last; nothing selected is out', async () => {
    await open();
    expect(row(a).role).toBe('out');
    expect(row(a).why).toBe('nothing selected in it');
    const options = row(a).options;
    expect(options[0]).toEqual(['auto', 'Selection (nothing selected)']);
    expect(options.at(-1)).toEqual(['out', 'Leave out']);
    expect(options.slice(1, -1).map(([, label]) => label)).toEqual(['A']);
    expect(sup.reason.value).toBe('Needs 2 structures with a selection or a chain picked, 0 has one');
  });

  it('a chain picked brings the structure in; the command names it as the node’s target; the reference is a select', async () => {
    await open();
    const chain = row(a).options[1][0];
    sup.choose(a, chain);
    expect(row(a)).toMatchObject({ role: 'reference', why: 'chain A', choice: chain });
    sup.choose(b, row(b).options[1][0]);
    expect(sup.reason.value).toBeUndefined();
    expect(sup.referenceOptions.value.map(([r]) => r)).toEqual([a, b]);
    sup.reference.set(b);
    expect(sup.structures()).toEqual([b, a]);
    // the copies sit together: the reference is moved away first, so what is superposed onto it is a change
    await plugin.api.structure.transform({
      structure: b,
      matrix: Mat4.fromTranslation(Mat4(), [30, -10, 5]) as never,
    });
    const { id, args } = sup.args();
    expect(id).toBe('superposition.by-chains');
    expect(args).toEqual({
      structures: [b, a],
      reference: b,
      targets: {
        [a]: { structures: [a], select: { node: chain } },
        [b]: { structures: [b], select: { node: row(b).options[1][0] } },
      },
      traceOnly: true,
      alignSequences: true,
    });
    sup.alignSequences.set(false);
    sup.traceOnly.set(false);
    expect(sup.args().args).toMatchObject({ traceOnly: false, alignSequences: false });
    sup.alignSequences.set(true);
    sup.traceOnly.set(true);
    const r = await sup.superpose();
    expect(r.ok, r.message).toBe(true);
    expect(runs.at(-1)?.id).toBe('superposition.by-chains');
    expect(sup.superposed.value).toMatchObject([{ structure: a, reference: b, fits: true }]);
  });

  it('TM-align takes the same picks and no alignment option; the selection is a pick too; Leave out takes one out', async () => {
    await open();
    await plugin.api.selection.set({ target: pick(a, 'A:10-20') });
    await plugin.api.selection.add({ target: pick(b, 'A:10-20') });
    expect(row(a)).toMatchObject({ role: 'reference', why: 'A 10–20 · 11 residues', choice: 'auto' });
    sup.method.set('by-tm-align');
    expect(sup.args()).toMatchObject({ id: 'superposition.by-tm-align' });
    expect(sup.args().args).not.toHaveProperty('alignSequences');
    expect(sup.args().args).not.toHaveProperty('targets');
    sup.choose(b, 'out');
    expect(row(b)).toMatchObject({ role: 'out', why: 'left out' });
    expect(sup.reason.value).toContain('Needs 2 structures');
    // a pick of chains is kept per kind: by ligands asks again
    sup.method.set('by-ligands');
    expect(row(b).choice).toBe('auto');
  });
});

describe('stale picks', () => {
  it('a pick of a structure that left does not come back with it (an undo puts it back under its ref)', async () => {
    await open();
    sup.choose(a, row(a).options[1][0]);
    expect(row(a).choice).not.toBe('auto');
    await plugin.api.structure.remove({ structure: a });
    await plugin.settle();
    flush();
    await plugin.api.history.undo();
    await plugin.settle();
    flush();
    expect(row(a).choice).toBe('auto');
  });
});

describe('by ligands (v5: a ligand per structure)', () => {
  it('lists the ligand residues of each structure, as the Entities rows name them', async () => {
    await open();
    sup.method.set('by-ligands');
    const ligands = row(a).options.slice(1, -1);
    expect(ligands.length).toBe(1);
    expect(ligands[0][1]).toMatch(/^REA /);
    sup.choose(a, ligands[0][0]);
    sup.choose(b, row(b).options[1][0]);
    expect(row(b)).toMatchObject({ role: 'moves', why: expect.stringMatching(/^ligand REA /) });
    const { id, args } = sup.args();
    expect(id).toBe('superposition.by-ligands');
    expect(args).toMatchObject({ structures: [a, b], reference: a });
    const r = await sup.superpose();
    expect(r.ok, r.message).toBe(true);
  });
});

describe('by atoms (v5: the atoms picked, paired in order)', () => {
  const atom = (ref: string, n: number) => ({ target: pick(ref, `A:${n}.CA`), granularity: 'element' as const });

  it('pairs the picks in order per structure, says why the counts differ, then runs with each structure’s atoms', async () => {
    await open();
    sup.method.set('by-atoms');
    expect(sup.reason.value).toBe('Needs atoms picked in 2 structures, 0 has them');
    await plugin.api.selection.set(atom(a, 10));
    await plugin.api.selection.add(atom(a, 12));
    await plugin.api.selection.add(atom(a, 14));
    await plugin.api.selection.add(atom(b, 10));
    await plugin.api.selection.add(atom(b, 12));
    expect(row(a)).toMatchObject({ role: 'reference', why: '3 atoms' });
    expect(row(b)).toMatchObject({ role: 'moves', why: '2 atoms' });
    expect(sup.reason.value).toBe('3 atoms in 1CBS, 2 in 1CBS (2)');
    expect(sup.pairs.value.map((p) => p.names.map((n) => n?.slice(0, 8)))).toEqual([
      ['CA · ILE', 'CA · ILE'],
      ['CA · SER', 'CA · SER'],
      ['CA · ASN', undefined],
    ]);
    expect(sup.pairColumns.value).toEqual(['1CBS', '1CBS (2)']);
    await plugin.api.selection.add(atom(b, 14));
    expect(sup.reason.value).toBeUndefined();
    const { id, args } = sup.args();
    expect(id).toBe('superposition.by-atoms');
    expect(Object.keys((args as { atoms: object }).atoms)).toEqual([a, b]);
    expect((args as { atoms: Record<string, unknown[]> }).atoms[a]).toHaveLength(3);
    const r = await sup.superpose();
    expect(r.ok, r.message).toBe(true);
    expect(runs.at(-1)?.id).toBe('superposition.by-atoms');
  });

  it('fewer than the plugin needs (3), said before any run', async () => {
    sup.method.set('by-atoms');
    await plugin.api.selection.set(atom(a, 10));
    await plugin.api.selection.add(atom(a, 12));
    await plugin.api.selection.add(atom(b, 10));
    await plugin.api.selection.add(atom(b, 12));
    expect(sup.reason.value).toBe('3 atoms per structure are needed, 2 picked');
  });
});

describe('by database and the methods', () => {
  it('every loaded structure takes part by its SIFTS mapping; the command is told the reference and trace only', () => {
    sup.method.set('by-database');
    expect(sup.rows.value.map((r) => [r.role, r.why])).toEqual([
      ['reference', 'its SIFTS mapping'],
      ['moves', 'its SIFTS mapping'],
    ]);
    expect(sup.args()).toEqual({ id: 'superposition.by-database', args: { reference: a, traceOnly: true } });
  });

  it('a method that cannot be used says why: with one structure loaded each is greyed, the one in effect gives Apply its reason', async () => {
    await open();
    expect(sup.methods.value.map((m) => m.disabled)).toEqual([undefined, undefined, undefined, undefined, undefined]);
    const one = await defaultPlugin();
    await load1cbs(one);
    const alone = new SelectionPanelModel({
      plugin: one,
      run: (id, args) => one.commands.run(id, args as never) as never,
    });
    expect((await alone.superposeSection()).methods.value.map((m) => m.disabled)).toEqual(
      Array(5).fill('Superposing needs 2 structures, 1 loaded'),
    );
    expect((await alone.superposeSection()).reason.value).toBe('Superposing needs 2 structures, 1 loaded');
    await alone.dispose();
    await one.dispose();
  });
});
