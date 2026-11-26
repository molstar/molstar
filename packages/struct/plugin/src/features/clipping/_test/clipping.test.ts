/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Selection } from '../../selection/index.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Clipping } from '../index.js';
import type { CutInfo } from '../index.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Clipping] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => clearScene(p.engine));

const clipOf = (ref: string) => RepresentationClip.get(p.engine.state.data.cells.get(ref)!.transform.params)!;
const cuts = async () => (await p.run<readonly CutInfo[]>('clipping.list')).data!;

describe('cuts (F-CLIP-1)', () => {
  it('a cut on a target is written into its representations; the same cut again returns the existing', async () => {
    const r = await p.run<{ ref: string }>('clipping.add', { target: 'polymer' });
    expect(r.changed).toBe(true);
    const ref = r.data!.ref;
    expect(clipOf(one.cartoon).objects).toHaveLength(1);
    expect(clipOf(one.cartoon).objects[0]).toMatchObject({ type: 'plane', tag: ref, invert: false });
    expect(clipOf(one.cartoon).variant).toBe('pixel');
    expect(await cuts()).toMatchObject([{ ref, shape: 'plane', representations: [one.cartoon], drawn: false }]);

    const again = await p.run<{ ref: string }>('clipping.add', { target: 'polymer' });
    expect(again.changed).toBe(false);
    expect(again.data!.ref).toBe(ref);
    expect(clipOf(one.cartoon).objects).toHaveLength(1);
  });

  it('every shape places, none or an unknown one is refused, a flip and a place are params', async () => {
    for (const shape of ['sphere', 'cube', 'cylinder', 'infiniteCone'] as const) {
      const r = await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape } });
      expect(r.changed).toBe(true);
      await p.run('clipping.remove', { ref: r.data!.ref });
    }
    await expect(p.run('clipping.add', { target: 'polymer', params: { shape: 'torus' } })).rejects.toMatchObject({
      code: 'struct.clipping.no-shape',
    });
    const flipped = await p.run<{ ref: string }>('clipping.add', {
      target: 'polymer',
      params: { invert: true, position: [1, 2, 3], direction: [0, 0, 1] },
    });
    expect(clipOf(one.cartoon).objects.at(-1)).toMatchObject({ invert: true, position: [1, 2, 3] });
    await p.run('clipping.remove', { ref: flipped.data!.ref });
  });

  it('a shape change keeps place, direction and size; update says when nothing changes', async () => {
    const ref = (
      await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube', size: 20 } })
    ).data!.ref;
    const before = clipOf(one.cartoon).objects[0];
    expect((await p.run('clipping.update', { ref, params: { shape: 'sphere' } })).changed).toBe(true);
    const after = clipOf(one.cartoon).objects[0];
    expect(after.type).toBe('sphere');
    expect(Array.from(after.position)).toEqual(Array.from(before.position));
    expect(Array.from(after.scale)).toEqual(Array.from(before.scale));
    expect(after.tag).toBe(ref);
    expect((await p.run('clipping.update', { ref, params: { shape: 'sphere' } })).changed).toBe(false);
    expect((await p.run('clipping.update', { ref, params: { invert: true, size: 30 } })).changed).toBe(true);
    expect(clipOf(one.cartoon).objects[0]).toMatchObject({ invert: true, scale: [30, 30, 30] });
    await expect(p.run('clipping.update', { ref: 'clip-nope', params: {} })).rejects.toMatchObject({
      code: 'struct.clipping.not-found',
    });
  });

  it('the cut is on the representations chosen: a cut taken off one stays on the other', async () => {
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await cuts())[0].representations).toEqual([one.cartoon, second.ref]);
    await p.run('clipping.update', { ref, params: { representations: [second.ref] } });
    expect(clipOf(one.cartoon).objects).toHaveLength(0);
    expect(clipOf(second.ref).objects).toHaveLength(1);
    await expect(p.run('clipping.add', { params: { representations: [one.polymer] } })).rejects.toMatchObject({
      code: 'struct.clipping.no-representation',
    });
  });

  it('remove and clear take the cuts out, with what they drew', async () => {
    const a = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    await p.run('clipping.add', { target: 'polymer', params: { shape: 'sphere' } });
    await p.run('clipping.show-cut', { ref: a, on: true });
    expect((await cuts()).map((c) => c.drawn)).toEqual([true, false]);
    expect((await p.run('clipping.remove', { ref: a })).changed).toBe(true);
    expect((await cuts()).map((c) => c.shape)).toEqual(['sphere']);
    expect((await p.run('clipping.clear')).changed).toBe(true);
    expect((await p.run('clipping.clear')).changed).toBe(false);
    expect(clipOf(one.cartoon).objects).toHaveLength(0);
  });

  it('a cut is drawn in the scene and the drawing is not cut', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await p.run('clipping.show-cut', { ref, on: true })).changed).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: true })).changed).toBe(false);
    expect((await cuts())[0].drawn).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: false })).changed).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: false })).changed).toBe(false);
  });

  it('keeps atoms whole against a cut and releases them', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' })).changed).toBe(true);
    expect((await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' })).changed).toBe(false);
    expect((await cuts())[0].kept).toBeGreaterThan(0);
    expect((await p.run('clipping.keep-whole', { ref, on: false, target: 'A:10-12' })).changed).toBe(true);
    expect((await cuts())[0].kept).toBe(0);
    await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' });
    expect((await p.run('clipping.release', { ref })).changed).toBe(true);
    expect((await p.run('clipping.release', { ref })).changed).toBe(false);
    expect((await cuts())[0].kept).toBe(0);
  });

  it('a cut past the engine’s six clipping groups cannot keep atoms whole', async () => {
    let last = '';
    for (let i = 0; i < 7; i++) {
      last = (
        await p.run<{ ref: string }>('clipping.add', {
          target: 'polymer',
          params: { shape: 'sphere', position: [i * 100, 0, 0] },
        })
      ).data!.ref;
    }
    await expect(p.run('clipping.keep-whole', { ref: last, on: true, target: 'A:10-12' })).rejects.toMatchObject({
      code: 'struct.clipping.cannot-keep',
    });
  });

  it('every clipping command conforms: params, results, effect, undo', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !c.id.startsWith('clipping.')).map((c) => [c.id, 'not clipping']),
    );
    const findings = await checkConformance(p.plugin, {
      cases: {
        'clipping.add': { target: 'polymer', params: { shape: 'sphere' } },
        'clipping.update': { ref, params: { invert: true } },
        'clipping.remove': { ref },
        'clipping.keep-whole': { ref, on: true, target: 'A:10-12' },
        'clipping.release': { ref },
        'clipping.show-cut': { ref, on: true },
      },
      skip,
    });
    expect(findings).toEqual([]);
  });
});
