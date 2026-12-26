/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  sceneFeatures,
  sceneTestPlugin,
  type SceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { Changed } from '../../models/scene-edit.js';

// A document marked in a run and gone back to in a later one (plugin › History › Checkpoint, Marks).

let level = 0;
let revision = 0;
const contexts: StructFeatureContext[] = [];
const feature = (id: string): StructFeature => ({
  id,
  title: id,
  commands: (ctx) => {
    contexts.push(ctx);
    const { checkpoint } = ctx;
    const command = (name: string, run: () => Promise<boolean> | void) => ({
      id: `${id}.${name}`,
      title: name,
      category: 'Test',
      effect: 'commit' as const,
      run: async () => ({ ...Changed(name), data: await run() }),
    });
    return [
      command('mark', () => checkpoint.mark('here')),
      command('back', () => checkpoint.backTo('here')),
      command('back-and-fail', async () => {
        await checkpoint.backTo('here');
        throw new Error('no');
      }),
      command('raise', () => {
        level++;
        revision++;
      }),
    ] as never;
  },
  ...(id === 'one'
    ? {
        init: (ctx) =>
          ctx.checkpoint.add({
            id: 'test-level',
            revision: () => revision,
            checkpoint: () => level,
            restore: (saved) => {
              level = saved as number;
              revision++;
            },
          }),
      }
    : {}),
});

let p: SceneTestPlugin;
let structure: string;
beforeEach(async () => {
  level = 0;
  p = await sceneTestPlugin({ features: [...sceneFeatures(), feature('one'), feature('two')] });
  ({ structure } = await load1cbs(p.engine));
  await p.settle();
});
afterEach(async () => {
  await clearScene(p.engine);
  p.dispose();
  contexts.length = 0;
});
const run = (id: string, args: object = {}) => p.run<boolean>(id as never, args as never);
const cells = () => [...p.engine.state.data.cells.keys()];
const steps = () => p.models.history.steps.value.length;

describe('a marked document', () => {
  it('is there again, tree and levels, in one step that an undo takes back', async () => {
    const data = p.models.scene.structureData(structure);
    const before = cells();
    await run('one.mark').catch(() => undefined);
    await run('one.raise');
    await run('representation.color', { target: 'polymer', color: 'red' });
    await run('component.remove', { ref: p.models.scene.children(structure, 'components').value[0].id }).catch(() => 0);
    const changed = cells();
    const count = steps();
    expect((await run('one.back')).data).toBe(true);
    expect(cells().sort()).toEqual(before.sort());
    expect(level).toBe(0);
    expect(p.models.looks.layers(structure).value).toEqual([]);
    // nothing of it was made again
    expect(p.models.scene.structureData(structure)).toBe(data);
    expect(steps()).toBe(count + 1);
    await run('history.undo');
    expect(cells().sort()).toEqual(changed.sort());
    expect(level).toBe(1);
  });

  it('is as it was when the run that went back fails', async () => {
    await run('one.mark').catch(() => undefined);
    await run('one.raise');
    await expect(run('one.back-and-fail')).rejects.toThrow('no');
    expect(level).toBe(1);
  });

  it("is its part's own, one a name, and none outside a run", async () => {
    await run('one.mark').catch(() => undefined);
    expect((await run('two.back')).data).toBe(false);
    for (const { checkpoint } of contexts) {
      expect(() => checkpoint.mark('here')).toThrow(/in a run or a group/);
      await expect(checkpoint.backTo('here')).rejects.toThrow(/in a run or a group/);
    }
  });
});
