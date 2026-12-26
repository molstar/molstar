/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Crn, mvsj } from '../../_test/cued-assets.js';
import { type DocumentPlugin, documentPlugin, part, structure } from '../../features/mvs/_test/document-kit.js';

// What a step that is not kept gives back of the view (plugin › History, The view of a step not kept).

let d: DocumentPlugin;
beforeEach(async () => {
  d = await documentPlugin();
  await d.say(mvsj(structure(Crn, [part(1), part(2)])));
  await d.run('selection.set', { target: 'chain A and resi 1-3' });
});
afterEach(() => d.p.dispose());

const selected = () => d.p.models.selection.summary.value?.label ?? '';
type Run = (id: string, args: object) => Promise<{ ok: boolean; message?: string }>;
/** A group of `work` that fails at its end. */
const failing = async (work: (run: Run) => Promise<unknown>) => {
  const r = await d.p.commands.group('A step', async (g) => {
    const run: Run = async (id, args) => {
      const o = await (g.run as unknown as Run)(id, args);
      if (!o.ok) throw new Error(`${id}: ${o.message}`);
      return o;
    };
    await work(run);
    throw new Error('It failed.');
  });
  expect(r).toMatchObject({ ok: false, message: 'It failed.' });
  await d.p.settle();
};
const structureRef = () => d.cells('structure-from-model')[0].transform.ref;

describe('a step that fails', () => {
  it('gives back the selection its runs changed, one of a group inside it too', async () => {
    const was = selected();
    await failing(async (run) => {
      await run('selection.set', { target: 'chain A and resi 8-12' });
      await run('selection.clear', {});
      await run('selection.set', { target: 'chain A and resi 20' });
      expect(selected()).not.toBe(was);
    });
    expect(selected()).toBe(was);
  });

  it('leaves what a person selected meanwhile', async () => {
    await failing(async (run) => {
      await run('selection.set', { target: 'chain A and resi 8-12' });
      await d.p.commands.run('selection.set', { target: 'chain A and resi 30' });
      await run('scene.describe', {});
    });
    const theirs = selected();
    await d.run('selection.set', { target: 'chain A and resi 30' });
    expect(theirs).toBe(selected());
  });

  it('gives back the selection it took with its structure', async () => {
    const was = selected();
    await failing((run) => run('structure.remove', { structure: structureRef() }));
    expect(selected()).toBe(was);
  });

  it('gives back the selection and the focus a switch took', async () => {
    await d.run('focus.set', { target: 'chain A and resi 5' });
    const was = [selected(), d.p.models.focus.state?.label];
    await failing((run) => run('structure.set-symmetry', { structure: structureRef(), symmetry: 'symmetry-mates' }));
    expect([selected(), d.p.models.focus.state?.label]).toEqual(was);
  });

  it('gives back what it hid', async () => {
    const hidden = () => [...d.data.cells.values()].filter((c) => c.state.isHidden).length;
    const { ref } = d.cells('structure-component')[0].transform;
    await failing(async (run) => {
      await run('component.set-visibility', { ref, visible: false });
      expect(hidden()).toBeGreaterThan(0);
    });
    expect(hidden()).toBe(0);
  });

  it('one kept holds nothing: a later failure gives back the selection before itself', async () => {
    await d.p.commands.group('Kept', async (g) => g.run('selection.set', { target: 'chain A and resi 8-12' } as never));
    const was = selected();
    await failing((run) => run('selection.clear', {}));
    expect(selected()).toBe(was);
  });
});
