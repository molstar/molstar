/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Structure } from '@molstar/model/structure';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Crn, mvsj } from '../../_test/cued-assets.js';
import { decoratedParent } from '../../engine/decorators.js';
import { type DocumentPlugin, documentPlugin, part, structure } from '../../features/mvs/_test/document-kit.js';
import { unrecorded } from '../types.js';

// A run or a group that is no step (plugin › History, Outside it).

let p: DocumentPlugin['p'];
beforeEach(async () => {
  const d = await documentPlugin();
  p = d.p;
  await d.say(mvsj(structure(Crn, [part(1), part(2)])));
  p.models.history.clear();
});
afterEach(() => p.dispose());

const labels = () =>
  [...p.host.engine.state.data.cells.values()]
    .map((c) => (c.transform.params as { label?: string } | undefined)?.label)
    .filter((l) => /^[mg]\d/.test(l ?? ''))
    .sort();
const add = (label: string, options: object = {}) =>
  p.commands.run('component.add', { target: 'polymer', label } as never, options as never);
const apart = unrecorded({ origin: 'host' as const });
const history = () => [p.models.history.steps.value.length, p.models.history.redoable.value.length];

describe('unrecorded', () => {
  it('a run and a group leave the steps, Undo and Redo as they are', async () => {
    await add('m1', { origin: 'person' });
    await add('g1', apart);
    const group = (fail: boolean) =>
      p.commands.group(
        'page',
        async ({ run }) => {
          await run('component.add', { target: 'polymer', label: 'g2' } as never);
          if (fail) throw new Error('no');
        },
        undefined,
        apart as never,
      );
    expect((await group(false)).ok).toBe(true);
    expect(labels()).toEqual(['g1', 'g2', 'm1']);
    expect(history()).toEqual([1, 0]);

    expect((await p.commands.run('history.undo')).ok).toBe(true);
    expect(labels()).toEqual([]);
    await add('g3', apart);
    expect(history()).toEqual([0, 1]);
    expect((await p.commands.run('history.redo')).ok).toBe(true);
    // (as it was when undone: who said the others says them again)
    expect(labels()).toEqual(['g1', 'g2', 'm1']);

    // one that fails is taken back all the same
    expect((await group(true)).ok).toBe(false);
    expect((await add('g4', { ...apart, signal: AbortSignal.abort() })).ok).toBe(false);
    expect(labels()).toEqual(['g1', 'g2', 'm1']);
    expect(history()).toEqual([1, 0]);
  }, 60_000);

  it('is not an option by name, and its answer says that Undo does not take it back', async () => {
    expect(await add('g1', apart)).toMatchObject({ ok: true, result: { undoable: false } });
    expect(history()).toEqual([0, 0]);
    expect(await add('m1', { origin: 'person', unrecorded: true })).toMatchObject({ ok: true });
    expect(history()).toEqual([1, 0]);
  }, 60_000);

  it('an undo pressed meanwhile waits for it, each press counted', async () => {
    await add('m1', { origin: 'person' });
    await add('m2', { origin: 'person' });
    const page = add('g1', apart);
    const presses = [1, 2].map(() => p.commands.run('history.undo', {}, { origin: 'person' }));
    expect((await Promise.all(presses)).map((r) => (r.ok ? 'ok' : r.message))).toEqual(['ok', 'ok']);
    expect((await page).ok).toBe(true);
    expect(history()).toEqual([0, 2]);
    expect(labels().filter((l) => l?.startsWith('m'))).toEqual([]);
  }, 60_000);

  it('one in the middle of a drag leaves it one step, and what the hand holds as the hand has it', async () => {
    const ref = p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const at = (x: number) => Mat4.fromTranslation(Mat4(), Vec3.create(x, 0, 0));
    const place = (x: number, options: object) =>
      p.commands.run('structure.transform', { structure: ref, matrix: at(x) } as never, options as never);
    const drag = { origin: 'person', gesture: 'drag' };
    const centre = (r: string) =>
      (p.host.engine.state.data.cells.get(r)!.obj!.data as Structure).boundary.sphere.center;
    const x = () => Math.round(centre(decoratedParent(p.host.engine, ref))[0] - centre(ref)[0]);
    await place(1, drag);
    await place(2, drag);
    expect((await place(9, apart)).ok).toBe(true);
    await add('g1', apart);
    await place(3, drag);
    expect(history()).toEqual([1, 0]);
    await place(9, apart);
    await p.idle?.();
    p.commands.endGesture('drag');
    await expect.poll(x).toBe(3);
    expect(history()).toEqual([1, 0]);
    // released: the page's word stands again
    await place(9, apart);
    expect(x()).toBe(9);
    expect(history()).toEqual([1, 0]);
  }, 60_000);
});
