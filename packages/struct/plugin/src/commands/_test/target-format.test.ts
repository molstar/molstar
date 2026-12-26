/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The target format over 1CBS (plugin › Commands › Menu, plugin › Targets): a query's language as the second control,
// a query explained, not-found, one completion row per structure; the reader's `<language>: <query>` and
// `@<structure>: <target>` forms read back what it prints.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructPluginSpec } from '../../default.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { createStructMenu } from '../menu.js';
import { TargetFormat } from '../menu-formats.js';

let p: StructPlugin;
beforeAll(async () => {
  p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: ['1cbs_updated.cif'],
  });
  const r = await p.api.data.loadUrl({ url: 'fixture:1cbs_updated.cif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
});
afterAll(() => p.dispose());

const ctx = () => p.commands.context.value;

describe('the reader’s qualified forms', () => {
  it('`<language>: <query>` reads in that language and prints back', () => {
    const t = p.targets.read('vmd: resname REA');
    expect(t.select).toEqual({ query: 'resname REA', language: 'vmd' });
    expect(p.targets.print(t)).toBe('vmd: resname REA');
    expect(p.targets.read('label:A:12').select).toHaveProperty('address');
  });

  it('`@<structure>: <target>` names the structure, and prints back', () => {
    const ref = p.models.scene.current.value[0]!;
    const t = p.targets.read(`@${ref}: ligand`);
    expect(t).toEqual({ select: { keyword: 'ligand' }, structures: [ref] });
    expect(p.targets.print(t)).toBe(`@${ref}: ligand`);
  });
});

describe('a node, by its row’s name', () => {
  const polymer = () => p.models.stateTree.nodes.find((n) => p.models.scene.get(n.ref)?.label === 'Polymer')!.ref;

  it('in every command’s field and in the text typed; the ref is what is sent', async () => {
    const ref = polymer();
    const menu = createStructMenu(p);
    for (const id of ['representation.wiggle', 'representation.color-by', 'representation.set']) {
      const o = menu.commands.open(id, { values: { target: `@${ref}` } });
      if (o.kind !== 'form') throw new Error(`${id}: ${o.kind}`);
      const target = () => o.invocation.sentence.value.find((f) => f.id === 'target')!;
      expect(target(), id).toMatchObject({ value: `@${ref}`, display: 'Polymer' });
      expect(o.invocation.args().target).toBe(`@${ref}`);
      o.invocation.focus('target');
      o.invocation.type(`@${ref}`);
      expect(o.invocation.choices.value!.items[0]).toMatchObject({ value: `@${ref}`, label: 'Polymer' });
      menu.commands.close();
    }
    expect(TargetFormat.label!(`@${ref}: ligand`, ctx())).toBe('ligand of Polymer');
    expect(TargetFormat.label!('chain A', ctx())).toBeUndefined();
  });

  it('beside its step in History', async () => {
    const r = await p.commands.run('representation.wiggle', { target: `@${polymer()}`, mode: 'uncertainty' });
    expect(r).toMatchObject({ ok: true });
    await p.settle();
    expect(p.models.history.steps.value).toContainEqual(
      expect.objectContaining({ label: 'Wiggle: Uncertainty', target: 'Polymer' }),
    );
    await p.commands.run('history.undo');
  });
});

describe('Amplitude, which only Uncertainty reads', () => {
  it('shows with it, goes with another mode; the caret goes to it as it shows', () => {
    const menu = createStructMenu(p);
    const o = menu.commands.open('representation.wiggle', {});
    if (o.kind !== 'form') throw new Error(o.kind);
    const ids = () => o.invocation.sentence.value.map((f) => f.id);
    expect(ids()).toEqual(['target', 'mode']);
    o.invocation.set('mode', 'uncertainty');
    expect(ids()).toEqual(['target', 'mode', 'scale']);
    o.invocation.focus('scale');
    o.invocation.set('mode', 'dynamics');
    expect(ids()).toEqual(['target', 'mode']);
    expect(ids()).toContain(o.invocation.state.value.field);
    menu.commands.close();
  });
});

describe('the target format', () => {
  it('EC-5: the language control only while the text is a query', () => {
    expect(TargetFormat.control!('ligand', ctx())).toBeUndefined();
    expect(TargetFormat.control!('A:12-40', ctx())).toBeUndefined();
    const c = TargetFormat.control!('resn REA', ctx())!;
    expect(c.default).toBe('pymol');
    expect(c.options.map(([v]) => v)).toEqual(expect.arrayContaining(['pymol', 'vmd', 'jmol', 'molscript']));
  });

  it('a query read by the control is its qualified text, which the format reads back as itself', () => {
    const r = TargetFormat.check('resname REA', ctx(), 'vmd');
    expect(r).toEqual({ ok: true, value: 'vmd: resname REA' });
    expect(TargetFormat.check('vmd: resname REA', ctx())).toEqual({ ok: true, value: 'vmd: resname REA' });
    expect(TargetFormat.check('resn REA', ctx(), 'pymol')).toEqual({ ok: true, value: 'resn REA' });
  });

  it('a query explained: its language, what it selects, where', () => {
    // one 1CBS, or two once the copy loaded (tests run in any order)
    const [row] = TargetFormat.complete('resn REA', ctx());
    expect(row).toMatchObject({
      value: 'resn REA',
      detail: expect.stringMatching(/^PyMOL · \d+ residues? · \d+ atoms$/),
    });
    expect(row!.explanation).toMatch(/^Read as a PyMOL query: resn REA\nSelects \d+ residues? · \d+ atoms in 1CBS/);
  });

  it('not-found: it reads, it names nothing (a warning, `not-found` for a host); unreadable is invalid', async () => {
    // the formats port is a menu model's (plugin › Commands › Menu)
    const menu = createStructMenu(p);
    expect(TargetFormat.check('chain Z', ctx())).toMatchObject({ ok: false, notFound: true });
    expect(await p.commands.run('focus.set', { target: 'chain Z' })).toMatchObject({
      ok: false,
      code: 'not-found',
      field: 'target',
    });
    const broken = TargetFormat.check('resn REA and (chain A', ctx());
    expect(broken).toMatchObject({ ok: false });
    expect((broken as { notFound?: boolean }).notFound).toBeUndefined();
    menu.dispose();
  });

  it('in two structures: one row each, the target in that one, named "1CBS" and "1CBS (2)" (EC-32)', async () => {
    const r = await p.api.data.loadUrl({ url: 'fixture:1cbs_updated.cif', copy: true }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    const rows = TargetFormat.complete('ligand', ctx()).filter((c) => c.label.endsWith('· ligand'));
    expect(rows.map((c) => c.label)).toEqual(['1CBS · ligand', '1CBS (2) · ligand']);
    for (const c of rows) {
      expect(TargetFormat.check(c.value, ctx())).toEqual({ ok: true, value: c.value });
      expect(p.targets.read(c.value).structures).toHaveLength(1);
    }
    // a command meant for one structure refuses it (focus focuses each: EC-72)
    expect(await p.commands.run('measurement.add-label', { target: 'ligand' })).toMatchObject({
      ok: false,
      code: 'invalid',
      detail: { code: 'struct.target.ambiguous' },
    });
  });
});

describe('one row per text', () => {
  it('a live word and a keyword of one name (all) are one row, empty or typed', () => {
    for (const text of ['', 'all']) {
      const values = TargetFormat.complete(text, ctx()).map((c) => c.value);
      expect(values.filter((v) => v === 'all')).toHaveLength(1);
      expect(new Set(values).size).toBe(values.length);
    }
  });
});

describe('EC-13: the selection’s count in its commands’ completions', () => {
  it('the `selection` row says what is selected now; nothing selected, it says so', async () => {
    const row = () => TargetFormat.complete('', ctx()).find((c) => c.value === 'selection')?.detail;
    await p.api.selection.clear();
    expect(row()).toBe('the current selection · nothing selected');
    await p.api.selection.set({ target: 'ligand' });
    expect(row()).toMatch(/^the current selection · \d+ residues? · \d+ atoms$/);
    await p.api.selection.clear();
  });

  it('a Select › By chain row counts what it would select, for its highlighted row', async () => {
    const menu = createStructMenu(p);
    try {
      const chain = p.commands.get('selection.set.chain.A');
      const count = await chain?.count?.({}, ctx(), new AbortController().signal);
      expect(count).toMatch(/^\d+ residues · \d+ atoms$/);
    } finally {
      menu.dispose();
    }
  });
});
