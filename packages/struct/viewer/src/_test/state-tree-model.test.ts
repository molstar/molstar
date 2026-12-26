/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State as Reactive } from '@molstar/core/reactive';
import { StateObject, StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StateNode } from '@molstar/struct-plugin/default';
import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { CellDraft, matchesOf, RootRef, StateTreePageModel } from '../views/state-tree/state-tree-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';
import { broken, Fragile, failedCell, fakeHost, fragile, Holder } from './state-tree-fixture.js';

// The state tree page's model (viewer › State tree), headless: a real plugin with 1CBS, every change a command run as
// the person's. F-TREE-1 (the rows, folds, filter, failed count, the cell's draft and Update, Retry, what is added).

let plugin: StructPlugin;
const ran: { id: string; args: object; ok: boolean }[] = [];
const run = async (id: string, args: object = {}) => {
  const r = await (
    plugin.commands as unknown as {
      run(id: string, a: object, o: object): Promise<StructResult>;
    }
  ).run(id, args, { origin: 'person' });
  ran.push({ id, args, ok: r.ok });
  await plugin.settle();
  return r;
};
let model: StateTreePageModel;
const nodes = () => plugin.models.stateTree.nodes;
const byKind = (kind: string) => nodes().find((n) => n.kind === kind)!;
const steps = () => plugin.models.history.steps.value.length;
// waited on, a busy machine's budget (a wait is a generous budget: CI is slower than a laptop), not 50 macrotasks
const until = (test: () => boolean) => waitUntil(() => expect(test()).toBe(true), { timeout: 60_000, interval: 5 });

beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});
beforeEach(async () => {
  fragile.max = Number.POSITIVE_INFINITY;
  await plugin.commands.run('session.clear', { confirm: true });
  await load1cbs(plugin);
  plugin.models.history.clear();
  model = new StateTreePageModel({ plugin, run });
  ran.length = 0;
});
afterEach(() => model.dispose());

/** A holder at the root and a fragile cell under it, both built. */
async function fragileTree() {
  const holder = await run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
  const h = (holder as { value?: { ref: string } }).value!.ref;
  const child = await run('state.apply', { parent: h, transformer: Fragile.id });
  return { holder: h, fragile: (child as { value?: { ref: string } }).value!.ref };
}

describe('the rows (F-TREE-1)', () => {
  it('every cell in tree order with its level; a fold is the cell’s cell:collapsed, run as no step', async () => {
    const all = nodes();
    expect(model.rows.value.map((r) => r.ref)).toEqual(all.map((n) => n.ref));
    expect(model.rows.value.map((r) => r.depth)).toEqual(all.map((n) => n.depth));
    const structure = byKind('structure');
    const before = steps();
    await model.setOpen(structure.ref, false);
    expect(ran.at(-1)).toMatchObject({ id: 'state.set-collapsed', args: { ref: structure.ref, collapsed: true } });
    expect(plugin.models.stateTree.get(structure.ref)!.collapsed).toBe(true);
    const refs = model.rows.value.map((r) => r.ref);
    expect(refs).toContain(structure.ref);
    expect(refs).not.toContain(byKind('component').ref);
    expect(model.expanded.value.has(structure.ref)).toBe(false);
    expect(steps()).toBe(before);
    await model.setOpen(structure.ref, true);
    expect(model.rows.value.map((r) => r.ref)).toContain(byKind('representation').ref);
  });

  it('a filter on label, transformer or ref keeps the matches and the cells above them, open', async () => {
    const structure = byKind('structure');
    await model.setOpen(structure.ref, false);
    const cartoon = byKind('representation');
    model.query.set('CARTOON');
    const shown = model.rows.value.map((r) => r.ref);
    expect(shown.at(-1)).toBe(cartoon.ref);
    expect(shown).toContain(structure.ref);
    // the folded structure shows open while filtering; its fold stays the cell's
    expect(model.expanded.value.has(structure.ref)).toBe(true);
    expect(plugin.models.stateTree.get(structure.ref)!.collapsed).toBe(true);
    model.query.set('ms-plugin.structure-component');
    expect(model.rows.value.map((r) => r.ref)).toContain(byKind('component').ref);
    model.query.set(cartoon.ref);
    expect(model.rows.value.at(-1)!.ref).toBe(cartoon.ref);
    model.query.set('nothing like it');
    expect(model.rows.value).toEqual([]);
  });

  it('opens at a cell: picked, the folds above it opened, a filter that hides it cleared', async () => {
    const structure = byKind('structure');
    const cartoon = byKind('representation');
    await model.setOpen(structure.ref, false);
    model.query.set('model');
    await model.openAt(cartoon.ref);
    expect(model.picked.value).toBe(cartoon.ref);
    expect(model.query.value).toBe('');
    expect(plugin.models.stateTree.get(structure.ref)!.collapsed).toBe(false);
    expect(model.rows.value.map((r) => r.ref)).toContain(cartoon.ref);
    // nothing there: nothing changes
    await model.openAt('nope');
    expect(model.picked.value).toBe(cartoon.ref);
  });

  it('a picked cell that goes is unpicked', async () => {
    const { holder, fragile: f } = await fragileTree();
    model.pick(f);
    expect(model.draft.value?.ref).toBe(f);
    await run('state.remove', { ref: holder });
    expect(model.picked.value).toBeUndefined();
    expect(model.draft.value).toBeUndefined();
  });
});

describe('a cell’s eye', () => {
  it('edits the key Scene’s eye of the cell edits: at what was asked at once', async () => {
    const { fragile: f } = await fragileTree();
    const eye = model.eye(f);
    const shown = () => (eye.on as { value: boolean }).value;
    expect(shown()).toBe(true);
    eye.run();
    expect(shown()).toBe(false);
    expect(plugin.commands.transactions.has(`cell:${f}/visible`)).toBe(true);
    await plugin.commands.transactions.idle();
    expect(plugin.models.stateTree.get(f)!.hidden).toBe(true);
  });
});

describe('the cell’s draft (F-TREE-1)', () => {
  it('edits stay in the form until Update: one state.update with the changed params, one step; undo follows', async () => {
    const { holder } = await fragileTree();
    model.pick(holder);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    expect(draft.dirty.value).toEqual([]);
    draft.form.value!.set('n', 3);
    expect(draft.dirty.value).toEqual(['n']);
    expect(plugin.models.stateTree.get(holder)!.label).toBe('Holder 1');
    const before = steps();
    expect(await draft.update()).toBe(true);
    await plugin.settle();
    expect(ran.filter((r) => r.id === 'state.update')).toEqual([
      { id: 'state.update', args: { ref: holder, params: { n: 3 } }, ok: true },
    ]);
    expect(steps()).toBe(before + 1);
    expect(plugin.models.stateTree.get(holder)!.label).toBe('Holder 3');
    await until(() => draft.dirty.value.length === 0);
    // undo: the form was not edited since, so it follows the cell
    await run('history.undo');
    await until(() => draft.form.value!.values.value.n === 1);
    expect(draft.dirty.value).toEqual([]);
  });

  it('a change from elsewhere loads into an unedited form; an edited one keeps the edit and says it is stale', async () => {
    const { holder } = await fragileTree();
    model.pick(holder);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    await run('state.update', { ref: holder, params: { n: 4 } });
    await until(() => draft.form.value!.values.value.n === 4);
    draft.form.value!.set('n', 6);
    await run('state.update', { ref: holder, params: { n: 5 } });
    await until(() => draft.stale.value);
    expect(draft.form.value!.values.value.n).toBe(6);
    // Reset: the cell's values back
    await draft.reset();
    expect(draft.form.value!.values.value.n).toBe(5);
    expect(draft.stale.value).toBe(false);
  });

  it('while the focus is in the form, a change from elsewhere waits until it leaves', async () => {
    const { holder } = await fragileTree();
    model.pick(holder);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    draft.editing.set(true);
    await run('state.update', { ref: holder, params: { n: 7 } });
    await new Promise((r) => setTimeout(r, 0));
    expect(draft.form.value!.values.value.n).toBe(1);
    draft.editing.set(false);
    await until(() => draft.form.value!.values.value.n === 7);
  });

  it('an Update that makes the cell fail is refused: the cell keeps its values, the draft its edit', async () => {
    const { fragile: f } = await fragileTree();
    fragile.max = 2;
    model.pick(f);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    draft.form.value!.set('k', 5);
    const before = steps();
    expect(await draft.update()).toBe(false);
    expect(ran.at(-1)).toMatchObject({ id: 'state.update', ok: false });
    expect(steps()).toBe(before);
    expect(plugin.models.stateTree.get(f)!.failed).toBe(false);
    expect(draft.form.value!.values.value.k).toBe(5);
    expect(draft.dirty.value).toEqual(['k']);
  });

  it('an Update of a failed cell is refused by the plugin, its values kept; Retry is state.update { force }, no step', async () => {
    const ref = await failedCell(plugin);
    expect(model.failed.value).toBe(1);
    model.pick(ref);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    draft.form.value!.set('n', 4);
    const before = steps();
    expect(await draft.update()).toBe(false);
    const refused = await (plugin.commands as unknown as { run(id: string, a: object): Promise<StructResult> }).run(
      'state.update',
      { ref, params: { n: 4 } },
    );
    expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.state.failed-cell' } });
    expect(plugin.models.stateTree.get(ref)!.failed).toBe(true);
    expect(draft.form.value!.values.value.n).toBe(4);
    expect(steps()).toBe(before);
    broken.fail = false;
    await model.retry(ref);
    expect(ran.at(-1)).toMatchObject({ id: 'state.update', args: { ref, params: {}, force: true }, ok: true });
    expect(plugin.models.stateTree.get(ref)!.failed).toBe(false);
    expect(steps()).toBe(before);
  });

  it('"…" of a failed cell: its actions and Add greyed with why, Retry, Remove', async () => {
    const host = fakeHost(20);
    const long = new StateTreePageModel(host);
    const menu = await long.menu('c19');
    expect(menu.map((i) => i.id)).toEqual(['action:a', 'add', 'retry', 'remove']);
    expect(menu[0].reason).toMatch(/failed/);
    expect(menu[1].items!.every((i) => !!i.reason)).toBe(true);
    menu[2].run();
    expect(host.runs.at(-1)).toMatchObject({ id: 'state.update', args: { ref: 'c19', force: true } });
    long.dispose();
  });

  it('a draft left with edits is kept, its row marked; picked again it resumes; a reset or its cell gone drops it', async () => {
    const { holder, fragile: f } = await fragileTree();
    model.pick(holder);
    const draft = model.draft.value!;
    await until(() => !!draft.form.value);
    draft.form.value!.set('n', 6);
    model.pick(f);
    expect(model.draft.value!.ref).toBe(f);
    expect(model.edited.value.has(holder)).toBe(true);
    model.pick(holder);
    expect(model.draft.value).toBe(draft);
    expect(draft.form.value!.values.value.n).toBe(6);
    // an unedited draft left goes
    model.pick(f);
    const child = model.draft.value!;
    model.pick(holder);
    model.pick(f);
    expect(model.draft.value).not.toBe(child);
    // a reset of the kept one (picked again) clears its mark; its cell gone drops it
    model.pick(holder);
    await draft.reset();
    expect(model.edited.value.has(holder)).toBe(false);
    draft.form.value!.set('n', 7);
    model.pick(f);
    expect(model.edited.value.has(holder)).toBe(true);
    await run('state.remove', { ref: holder });
    expect(model.edited.value.size).toBe(0);
    expect(model.draft.value).toBeUndefined();
  });

  it('reads that land out of order: the latest wins', async () => {
    const pending: { args: { ref: string }; resolve: (v: unknown) => void }[] = [];
    const host = fakeHost(3);
    (host.plugin as unknown as { commands: unknown }).commands = {
      run: (_id: string, args: { ref: string }) => new Promise((resolve) => pending.push({ args, resolve })),
    };
    const node = new Reactive<StateNode | undefined>(host.plugin.models.stateTree.get('c1'));
    const draft = new CellDraft(host, 'c1');
    draft.follow(node);
    const def = { n: PD.Numeric(0) };
    const answer = (n: number) => ({ ok: true, value: { definition: def, values: { n } }, result: {} });
    pending[0].resolve(answer(1));
    await until(() => !!draft.form.value);
    node.set({ ...node.value! });
    node.set({ ...node.value! });
    expect(pending.length).toBe(3);
    pending[2].resolve(answer(3));
    await until(() => draft.form.value!.values.value.n === 3);
    pending[1].resolve(answer(2));
    await new Promise((r) => setTimeout(r, 0));
    expect(draft.form.value!.values.value.n).toBe(3);
    draft.dispose();
  });
});

describe('what is added (F-TREE-1, v5’s actions)', () => {
  it('"…" offers v5’s actions, Add (the transformers), Retry when failed, Remove', async () => {
    const structure = byKind('structure');
    const items = await model.menu(structure.ref);
    const ids = items.map((i) => i.id);
    expect(ids).toContain('action:'.concat(ids.find((i) => i.startsWith('action:'))!.slice(7)));
    expect(items.find((i) => i.id === 'add')!.items!.map((i) => i.label)).toContain('Component…');
    expect(ids.at(-1)).toBe('remove');
    expect(ids).not.toContain('retry');
    const root = await model.menu(RootRef);
    expect(root.map((i) => i.label)).toEqual(expect.arrayContaining(['Download Structure…', 'Open Files…']));
    expect(root.map((i) => i.id)).not.toContain('remove');
  });

  it('a v5 action from "…" opens its form at v5’s defaults; Apply runs state.run-action with its values', async () => {
    const structure = byKind('structure');
    const items = await model.menu(structure.ref);
    const custom = items.find((i) => i.label === 'Custom Structure Properties…')!;
    custom.run();
    const adding = model.adding.value!;
    expect(adding).toMatchObject({ parent: structure.ref, kind: 'action' });
    await until(() => !!adding.form.value);
    expect(Object.keys(adding.form.value!.params)).toContain('properties');
    expect(await model.applyAdding()).toBe(true);
    expect(ran.at(-1)).toMatchObject({ id: 'state.run-action', args: { ref: structure.ref }, ok: true });
    expect(model.adding.value).toBeUndefined();
  });

  it('what is being added is kept across a pick: the same choice resumes it; Cancel drops it', async () => {
    const component = byKind('component');
    const items = await model.menu(component.ref);
    const repr = items.find((i) => i.id === 'add')!.items!.find((i) => i.id.endsWith('structure-representation-3d'))!;
    repr.run();
    const adding = model.adding.value!;
    await until(() => !!adding.form.value);
    model.pick(byKind('structure').ref);
    expect(model.adding.value).toBeUndefined();
    repr.run();
    expect(model.adding.value).toBe(adding);
    model.cancelAdding();
    repr.run();
    expect(model.adding.value).not.toBe(adding);
    model.cancelAdding();
  });

  it('a transformer from Add opens its form; Add applies it (one step) and picks the new cell; Cancel leaves', async () => {
    const component = byKind('component');
    const items = await model.menu(component.ref);
    const repr = items.find((i) => i.id === 'add')!.items!.find((i) => i.id.endsWith('structure-representation-3d'))!;
    repr.run();
    const adding = model.adding.value!;
    await until(() => !!adding.form.value);
    const before = steps();
    expect(await model.applyAdding()).toBe(true);
    expect(ran.at(-1)).toMatchObject({ id: 'state.apply', args: { parent: component.ref }, ok: true });
    expect(steps()).toBe(before + 1);
    expect(plugin.models.stateTree.get(model.picked.value!)!.kind).toBe('representation');
    repr.run();
    model.cancelAdding();
    expect(model.adding.value).toBeUndefined();
  });
});

describe('Cancel while what is added is applied', () => {
  it('is refused with why: the cell is added, and the form closes by itself', async () => {
    const component = byKind('component');
    const items = await model.menu(component.ref);
    const repr = items.find((i) => i.id === 'add')!.items!.find((i) => i.id.endsWith('structure-representation-3d'))!;
    repr.run();
    const adding = model.adding.value!;
    await until(() => !!adding.form.value);
    expect(adding.held.value).toBeUndefined();
    const applied = model.applyAdding();
    expect(adding.held.value).toMatch(/being applied/);
    model.cancelAdding();
    expect(model.adding.value).toBe(adding);
    expect(await applied).toBe(true);
    expect(adding.held.value).toBeUndefined();
    expect(model.adding.value).toBeUndefined();
    expect(plugin.models.stateTree.get(model.picked.value!)!.kind).toBe('representation');
  });
});

describe('a long tree (EC-205)', () => {
  it('10,000 cells: every one a row, the filter over all of them in one pass', () => {
    const host = fakeHost(10_000);
    const long = new StateTreePageModel(host);
    expect(long.rows.value.length).toBe(10_000);
    expect(long.failed.value).toBe(1);
    long.query.set('Cell 9999');
    const shown = long.rows.value.map((r) => r.ref);
    expect(shown.at(-1)).toBe('c9999');
    expect(shown).toEqual(['c0', 'c9', 'c99', 'c999', 'c9999']);
    expect(matchesOf(host.plugin.models.stateTree.nodes, '')).toBeUndefined();
    long.dispose();
  });
});
