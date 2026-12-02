/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move's model in Node (viewer › Selection › Panel, Move): the models listed, the one shown (the selection's
// structure, a pick), its pose as numbers (each row's edit a transaction: one `move.set`, a press one step), Reset; every action a command.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { MoveSectionModel } from '../views/selection/move-model.js';
import { SelectionPanelModel } from '../views/selection/selection-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

let plugin: StructPlugin;
let model: SelectionPanelModel;
let move: MoveSectionModel;
const runs: { id: string; args: object }[] = [];
/** Every run the plugin made (a pose's transaction sends through the plugin, not the host). */
const sent: { id: string; args: object }[] = [];
const lastSet = () => sent.filter((x) => x.id === 'move.set').at(-1);
const run = (id: string, args: object = {}, options?: { gesture?: string }): Promise<StructResult> => {
  runs.push({ id, args });
  return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(
    id,
    args,
    { origin: 'person', ...options },
  );
};

beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await load1cbs(plugin);
  model = new SelectionPanelModel({ plugin, run });
  move = await model.moveSection();
  plugin.events.command.subscribe((e) => sent.push({ id: e.id, args: e.args as object }));
});
afterAll(async () => {
  await model.dispose();
  await plugin.dispose();
});
afterEach(async () => {
  runs.length = 0;
  sent.length = 0;
  await plugin.api.selection.clear();
});

const close = (a: ArrayLike<number>, b: readonly number[]) => b.forEach((x, i) => expect(a[i]).toBeCloseTo(x, 3));

describe('Move (viewer › Selection › Panel, Move)', () => {
  it('the models that can be moved; the one shown the closest holding the selection, else the first; a pick shows another', async () => {
    const m = move;
    // the structures, each followed by its components (each moves apart from it)
    const roots = m.models.value.filter((x) => x.kind === 'structure');
    expect(roots).toHaveLength(2);
    expect(m.models.value[1].kind).toBe('component');
    const [a, b] = roots;
    expect(m.shown.value?.ref).toBe(a.ref);
    // a ligand selected: its component shown, not its structure (decided by the author, 2026-11-30)
    await plugin.api.selection.set({ target: { structures: [b.ref], select: { keyword: 'ligand' } } });
    await vi.waitFor(
      () => {
        if (m.shown.value?.kind !== 'component') throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    expect(m.shown.value).toMatchObject({ kind: 'component' });
    expect(m.shown.value?.label).toMatch(/ of /);
    const component = plugin.models.scene.get(m.shown.value!.ref)!;
    expect(component.parent === b.ref || plugin.models.scene.get(component.parent!)?.parent === b.ref).toBe(true);
    await m.pick(a.ref);
    expect(m.shown.value?.ref).toBe(a.ref);
    m.picked.set(undefined);
    await plugin.api.selection.clear();
    await vi.waitFor(
      () => {
        if (m.shown.value?.ref !== a.ref) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
  });

  it('the pose as numbers: a position typed is one `move.set`, the form follows; Reset is one `move.reset`', async () => {
    const m = move;
    const ref = m.shown.value!.ref;
    const from = Array.from(m.pose.values.value.position);
    const to = Vec3.create(from[0] + 10, from[1], from[2]);
    const steps = plugin.models.history.steps.value.length;
    m.pose.set('position', to);
    // shown at once, in every reader of the poses (committed ⊕ pending)
    close(m.shown.value!.pose.position, Array.from(to));
    await plugin.commands.transactions.idle();
    await plugin.settle();
    await m.refresh();
    expect(lastSet()?.args).toMatchObject({ ref, position: Array.from(to) });
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    close(m.shown.value!.pose.position, Array.from(to));
    m.pose.set('angle', 45);
    await plugin.commands.transactions.idle();
    await plugin.settle();
    await m.refresh();
    expect(lastSet()?.args).toMatchObject({ ref, rotation: { axis: [0, 0, 1], angle: 45 } });
    expect(m.shown.value!.pose.rotation.angle).toBeCloseTo(45, 3);
    await m.reset();
    expect(runs.at(-1)).toEqual({ id: 'move.reset', args: { ref } });
    close(m.pose.values.value.position, from);
    expect(m.pose.values.value.angle).toBe(0);
  });

  it('a component made from the selection after it was selected: the closest is read again (a step)', async () => {
    const m = move;
    const b = m.models.value.filter((x) => x.kind === 'structure')[1];
    await plugin.api.selection.set({ target: { structures: [b.ref], select: { address: 'A:20-22' } } });
    const settle = async (ok: () => boolean) => {
      await vi.waitFor(
        () => {
          if (!ok()) throw new Error('not yet');
        },
        { timeout: 10_000, interval: 0 },
      );
    };
    await settle(() => m.closest.value !== undefined);
    const before = m.closest.value;
    const made = await run('component.add', { target: 'selection', label: 'Three' });
    expect(made.ok, made.message).toBe(true);
    await settle(() => m.closest.value !== before);
    expect(m.shown.value?.label).toMatch(/^Three of /);
    await plugin.api.selection.clear();
  });

  it('the copies are told apart as Scene tells them (sceneDisplayLabels), not both by the plain label', () => {
    const [a, b] = move.models.value.filter((x) => x.kind === 'structure');
    expect(a.label).toBe(b.label);
    const la = move.labels.value.get(a.ref);
    const lb = move.labels.value.get(b.ref);
    expect(la).toBeTruthy();
    expect(la).not.toBe(lb);
    // their components too: "Polymer of 1CBS" and "Polymer of 1CBS (2)", never the same twice
    const parts = move.models.value.filter((x) => x.kind === 'component').map((x) => move.labels.value.get(x.ref));
    expect(parts.length).toBeGreaterThan(1);
    expect(new Set(parts).size).toBe(parts.length);
  });

  it('an axis typed while the turn is 0 stays; the turn then goes about it', async () => {
    const m = move;
    const ref = m.shown.value!.ref;
    expect(m.pose.values.value.angle).toBe(0);
    m.pose.set('axis', Vec3.create(0, 1, 0));
    await plugin.commands.transactions.idle();
    await plugin.settle();
    await m.refresh();
    close(m.pose.values.value.axis, [0, 1, 0]);
    m.pose.set('angle', 30);
    await plugin.commands.transactions.idle();
    await plugin.settle();
    await m.refresh();
    expect(lastSet()?.args).toMatchObject({ ref, rotation: { axis: [0, 1, 0], angle: 30 } });
    close(m.pose.values.value.axis, [0, 1, 0]);
    await m.reset();
    expect(m.pose.values.value.angle).toBe(0);
  });

  it('a press on the numbers (a drag) is one transaction: one step', async () => {
    const m = move;
    const from = Array.from(m.pose.values.value.position);
    const steps = plugin.models.history.steps.value.length;
    m.pose.begin('position');
    for (const dx of [1, 2, 3]) {
      m.pose.set('position', Vec3.create(from[0] + dx, from[1], from[2]));
      await plugin.settle();
    }
    m.pose.commit('position');
    await plugin.commands.transactions.idle();
    await run('selection.clear');
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await m.reset();
  });
});
