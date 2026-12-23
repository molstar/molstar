/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// While the runs' chunk loads (plugin › Commands › Lazy): a superposition cancelled or its plugin disposed then does
// nothing later, and the list needs no chunk. The tests go in order: the chunk stays away until the last one.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { cellVersions } from '../../../load/made.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';
import { Superposition } from '../index.js';

const chunk = vi.hoisted(() => {
  let resolve!: () => void;
  const promise = new Promise<void>((r) => (resolve = r));
  return { asked: 0, promise, resolve };
});
vi.mock('../run.js', async (original) => {
  chunk.asked++;
  await chunk.promise;
  return original();
});

const make = async () => {
  const p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Superposition] });
  const a = await load1cbs(p.engine, '1cbs-a');
  const b = await load1cbs(p.engine, '1cbs-b');
  await p.settle();
  await p.run('structure.transform', {
    structure: b.structure,
    matrix: Mat4.fromTranslation(Mat4(), [30, -10, 5]),
  });
  return { p, reference: b.structure, moved: a.structure };
};
const superpose = (p: SceneTestPlugin, reference: string, signal?: AbortSignal) =>
  p.plugin.commands.run('superposition.by-chains', { reference }, { signal });

describe('while the superpositions’ chunk loads', () => {
  let made: Awaited<ReturnType<typeof make>>;
  beforeAll(async () => {
    made = await make();
  });
  afterAll(() => made.p.dispose());

  it('the list answers without it', async () => {
    expect((await made.p.run('superposition.list')).data).toEqual([]);
    expect(chunk.asked).toBe(0);
  });

  it('the plugin disposed: the run ends and so does the dispose, though the load never does', async () => {
    const { p, reference } = await make();
    const run = superpose(p, reference);
    await vi.waitFor(() => expect(chunk.asked).toBe(1));
    await p.dispose();
    expect(await run).toMatchObject({ ok: false, detail: { code: 'struct.plugin.disposed' } });
  });

  it('cancelled: the scene and the history as they were, also once it is there; the next run superposes', async () => {
    const { p, reference, moved } = made;
    const { models } = p.plugin;
    const cells = cellVersions(p.engine);
    const steps = models.history.steps.value.length;
    const cancel = new AbortController();
    const run = superpose(p, reference, cancel.signal);
    await vi.waitFor(() => expect(p.plugin.commands.runs.value.some((r) => r.status === 'running')).toBe(true));
    await new Promise((r) => setTimeout(r, 20));
    cancel.abort();
    expect(await run).toMatchObject({ ok: false, code: 'aborted' });
    chunk.resolve();
    await vi.dynamicImportSettled();
    await p.settle();
    expect(cellVersions(p.engine)).toEqual(cells);
    expect(models.history.steps.value).toHaveLength(steps);
    expect(await superpose(p, reference)).toMatchObject({ ok: true });
    expect((await p.run('superposition.list')).data).toMatchObject([{ structure: moved, reference }]);
  });
});
