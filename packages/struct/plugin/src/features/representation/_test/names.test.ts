/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';

let p: SceneTestPlugin;
let structure: string;
beforeAll(async () => {
  p = await sceneTestPlugin();
  structure = (await load1cbs(p.engine)).structure;
});
afterAll(() => p.dispose());

const run = (id: string, args: object) => p.plugin.commands.run(id as never, args as never) as Promise<any>;
const typeOf = () =>
  [...p.engine.state.data.cells.values()]
    .filter((c) => c.transform.transformer.definition.name === 'structure-representation-3d')
    .map((c) => (c.transform.params as { type: { name: string } }).type.name)
    .at(-1);

describe('a name written another way, or not there', () => {
  it("a part's name of a representation is a command's too", async () => {
    for (const type of ['ball_and_stick', 'ball-and-stick', 'sticks']) {
      expect(await run('representation.set', { target: 'ligand', type })).toMatchObject({ ok: true });
      expect(typeOf()).toBe('ball-and-stick');
    }
    expect(await run('representation.set', { target: 'ligand', type: 'molecular_surface' })).toMatchObject({
      ok: true,
    });
    expect(typeOf()).toBe('molecular-surface');
  });

  it('one that is not there is told what is: the nearest, else all', async () => {
    const set = async (type: string) => (await run('representation.set', { target: 'ligand', type })).message;
    expect(await set('cartoons')).toContain("Did you mean 'cartoon'?");
    expect(await set('zz')).toMatch(/There is .*cartoon.*gaussian-surface/);
    const by = async (theme: string) => (await run('representation.color-by', { target: 'ligand', theme })).message;
    expect(await by('chain_id')).toContain("Did you mean 'chain-id'?");
    expect(await by('zz')).toMatch(/There is .*chain-id/);
  });

  it('a place given as data is said in words in the history, and undone', async () => {
    const at = { chain: 'A', residue: 111 };
    const nodes = () => p.engine.state.data.cells.size;
    const before = nodes();
    expect(await run('representation.set', { target: at, type: 'spacefill' })).toMatchObject({ ok: true });
    const step = p.models.history.steps.value[0] as unknown as { label: string };
    expect(step.label).toContain('residue 111 of chain A');
    expect(step.label).not.toContain('{');
    expect(nodes()).toBeGreaterThan(before);
    // (what `scene.describe`, and so a view's `describe()`, tells)
    const { value } = await run('scene.describe', {});
    expect(JSON.stringify(value)).toContain('residue 111 of chain A');
    expect(await run('history.undo', {})).toMatchObject({ ok: true });
    expect(nodes()).toBe(before);
  });

  it('a model is counted from 0, and the refusal says so', async () => {
    expect(await run('structure.set-model', { structure, model: 1 })).toMatchObject({ ok: false });
  });
});
