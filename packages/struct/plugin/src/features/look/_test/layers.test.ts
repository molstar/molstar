/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';

// Style layers on 1CBS (plugin › Themes › Layers): nodes over targets, compiled into the engine's layer cells.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const layers = () => p.models.looks.layers(one.structure).value;
const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));
/** The engine's layer cells under a representation: transformer name and the layers' colors or values. */
const compiled = (repr: string) =>
  [...(p.engine.state.data.tree.children.get(repr)?.values() ?? [])].map((c) => {
    const t = p.engine.state.data.cells.get(c)!.transform;
    const entries = (t.params as { layers: { color?: number; value?: number; bundle: { elements: unknown[] } }[] })
      .layers;
    return { kind: t.transformer.definition.name, values: entries.map((e) => e.color ?? e.value) };
  });

describe('style layers (F-REPR-5)', () => {
  it('color on a target is a color layer compiled into the engine; the same place again recolors it', async () => {
    const r = await p.run<{ ref: string }>('representation.color', { target: 'polymer', color: '#ff8800' });
    expect(r.data!.ref).toBe(`${one.structure}/looks/l1`);
    expect(layers().map((l) => [l.kind, l.value, l.matches])).toEqual([['color', 0xff8800, 'some']]);
    expect(compiled(one.cartoon)).toEqual([
      { kind: 'overpaint-structure-representation-3d-from-bundle', values: [0xff8800] },
    ]);
    // a second color on the same atoms replaces the first (config.themes.layers.samePlace)
    await p.run('representation.color', { target: 'polymer', color: 'blue' });
    expect(layers().map((l) => l.value)).toEqual([0x0000ff]);
    expect(compiled(one.cartoon)[0].values).toEqual([0x0000ff]);
    const again = await p.run('representation.color', { target: 'polymer', color: 'blue' });
    expect(again.changed).toBe(false);
  });

  it('`types` (v5’s "representations"): only those types’ representations get the layer; another type is its own place', async () => {
    await p.run('representation.color', { target: 'polymer', color: 0xff0000, types: ['spacefill'] });
    expect(layers().map((l) => l.types)).toEqual([['spacefill']]);
    // the cartoon is not a spacefill: no layer cell on it
    expect(compiled(one.cartoon)).toEqual([]);
    await p.run('representation.color', { target: 'polymer', color: 0x00ff00, types: ['cartoon'] });
    expect(layers().map((l) => l.value)).toEqual([0xff0000, 0x00ff00]);
    expect(compiled(one.cartoon)[0].values).toEqual([0x00ff00]);
    // an empty list is every type, as none
    await p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5, types: [] });
    expect(layers().at(-1)?.types).toBeUndefined();
  });

  it('kinds stack in order; move, update, remove and clear are one step each and undo exactly', async () => {
    const start = tree();
    await p.run('representation.color', { target: 'polymer', color: 0xff0000 });
    const t = await p.run<{ ref: string }>('representation.add-layer', {
      target: 'polymer',
      kind: 'transparency',
      value: 0.5,
    });
    await p.run('representation.color', { target: '(sel.atom.res (= atom.resname ALA))', color: 0x00ff00 });
    expect(layers().map((l) => l.kind)).toEqual(['color', 'transparency', 'color']);
    expect(compiled(one.cartoon).map((c) => c.values)).toEqual([[0xff0000, 0x00ff00], [0.5]]);
    await p.run('representation.move-layer', { ref: t.data!.ref, to: 0 });
    expect(layers().map((l) => l.kind)).toEqual(['transparency', 'color', 'color']);
    await p.run('representation.update-layer', { ref: t.data!.ref, value: 0.25 });
    expect(compiled(one.cartoon).find((c) => c.kind.startsWith('transparency'))!.values).toEqual([0.25]);
    await p.run('representation.remove-layer', { ref: t.data!.ref });
    expect(compiled(one.cartoon).map((c) => c.kind)).toEqual(['overpaint-structure-representation-3d-from-bundle']);
    const steps = p.models.history.steps.value.length;
    await p.run('representation.clear-layers', { structure: one.structure });
    expect(layers()).toEqual([]);
    expect(compiled(one.cartoon)).toEqual([]);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    for (let i = 0; i < 7; i++) await p.run('history.undo');
    expect(tree()).toBe(start);
  });

  it('two color layers over overlapping targets, the later removed: the earlier shows again on the overlap; one undo restores it (EC-315)', async () => {
    await p.run('representation.color', { target: 'polymer', color: 0xff0000 });
    const later = await p.run<{ ref: string }>('representation.color', {
      target: '(sel.atom.res (= atom.resname ALA))',
      color: 0x00ff00,
    });
    // the later layer paints over the earlier one's: both compiled, in order
    expect(layers().map((l) => l.value)).toEqual([0xff0000, 0x00ff00]);
    expect(compiled(one.cartoon).map((c) => c.values)).toEqual([[0xff0000, 0x00ff00]]);
    const steps = p.models.history.steps.value.length;
    await p.run('representation.remove-layer', { ref: later.data!.ref });
    expect(layers().map((l) => l.value)).toEqual([0xff0000]);
    expect(compiled(one.cartoon).map((c) => c.values)).toEqual([[0xff0000]]);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    await p.run('history.undo');
    expect(layers().map((l) => l.value)).toEqual([0xff0000, 0x00ff00]);
    expect(compiled(one.cartoon).map((c) => c.values)).toEqual([[0xff0000, 0x00ff00]]);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('the last said wins: a place that a later layer lies over goes last, else it stays where it is', async () => {
    const ALA = '(sel.atom.res (= atom.resname ALA))';
    const color = (target: string, c: string, types?: string[]) =>
      p.run('representation.color', { target, color: c, ...(types ? { types } : {}) });
    await color('polymer', 'red');
    await color(ALA, 'blue');
    await color('ligand', 'lime');
    const first = layers()[0].ref;
    // the same color again is a change: blue lay over it
    expect((await color('polymer', 'red')).changed).toBe(true);
    expect(layers().map((l) => l.value)).toEqual([0x00ff00, 0xff0000]);
    expect(layers()[1].ref).toBe(first);
    expect(compiled(one.cartoon)[0].values).toEqual([0x00ff00, 0xff0000]);
    expect((await color('polymer', 'red')).changed).toBe(false);
    // nothing later touches the ligand; a layer of another type or of the same color is not over it
    await color('ligand', 'yellow');
    expect(layers().map((l) => l.value)).toEqual([0xffff00, 0xff0000]);
    await color(ALA, 'red');
    expect((await color('polymer', 'red')).changed).toBe(false);
    await color('polymer', 'blue', ['spacefill']);
    await color('polymer', 'red');
    expect(layers().map((l) => l.value)).toEqual([0xffff00, 0xff0000]);
    await color('polymer', 'red', ['cartoon']);
    await color('polymer', 'cyan', ['spacefill']);
    expect(layers().map((l) => l.value)).toEqual([0xffff00, 0xff0000, 0xff0000, 0x00ffff]);
  });

  describe('a layer wholly under a later one of its kind', () => {
    const color = (target: string, c: string, types?: string[]) =>
      p.run<{ ref: string }>('representation.color', { target, color: c, ...(types ? { types } : {}) });
    const values = () => layers().map((l) => l.value);

    it('goes as the later one is added, one step; an undo has it again', async () => {
      for (const r of ['A:1', 'A:2-5', 'A:4-9', '(sel.atom.res (= atom.resname ALA))']) await color(r, 'red');
      await color('ligand', 'lime');
      const before = tree();
      await color('polymer', 'blue');
      expect(values()).toEqual([0x00ff00, 0x0000ff]);
      expect(compiled(one.cartoon)[0].values).toEqual([0x00ff00, 0x0000ff]);
      await p.run('history.undo');
      expect(tree()).toBe(before);
    });

    it('stays where it still shows, or may: partly over, other types, another kind, a hide, atoms told by distance', async () => {
      // (told by where atoms are: at another frame it reaches past the polymer)
      const near = { select: { around: { address: 'A:45' }, radius: 5 } };
      await color('A:1-20', 'red');
      await color('A:10-30', 'blue');
      await color('A:1-30', 'lime', ['spacefill']);
      expect(values()).toEqual([0xff0000, 0x0000ff, 0x00ff00]);
      await p.run('representation.add-layer', { target: 'A:1-30', kind: 'transparency', value: 0.5 });
      await p.run('representation.hide', { target: 'A:1-30' });
      await p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.2 });
      expect(values()).toEqual([0xff0000, 0x0000ff, 0x00ff00, 1, 0.2]);
      await color(near as never, 'yellow');
      await color('polymer', 'cyan');
      expect(
        layers()
          .filter((l) => l.kind === 'color')
          .map((l) => l.value),
      ).toEqual([0xffff00, 0x00ffff]);
    });

    it('stays while a slider has it open', async () => {
      await p.run('representation.add-layer', { target: 'A:45', kind: 'transparency', value: 0.2 });
      const tx = p.models.looks.editLayer(layers()[0].ref);
      tx.update(0.9);
      await p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5 });
      expect(layers()).toHaveLength(2);
      await tx.commit();
      await p.settle();
      expect(values()).toEqual([0.9, 0.5]);
    });

    it('a new value for one that several others hide says what lies over it', async () => {
      const own = (await color('A:10-20', 'red')).data!.ref;
      await color('A:1-15', 'blue');
      const said = (await p.run('representation.update-layer', { ref: own, value: 'lime' })).message;
      expect(said).toBe('Changed a part’s color');
      await color('A:14-30', 'yellow');
      const r = await p.run('representation.update-layer', { ref: own, value: 'cyan' });
      expect(r.message).toBe('Changed a part’s color, but none of it shows: 128 atoms and 139 atoms lie over it');
    });
  });

  it('hide after a show of a part, or after a transparency over it, hides again', async () => {
    const ALA = '(sel.atom.res (= atom.resname ALA))';
    const last = () =>
      compiled(one.cartoon)
        .find((c) => c.kind.startsWith('transparency'))!
        .values.at(-1);
    await p.run('representation.hide', { target: 'polymer' });
    await p.run('representation.show', { target: ALA });
    expect((await p.run('representation.hide', { target: 'polymer' })).changed).toBe(true);
    expect(last()).toBe(1);
    expect((await p.run('representation.hide', { target: 'polymer' })).changed).toBe(false);
    await p.run('representation.add-layer', { target: 'all', kind: 'transparency', value: 0.5 });
    expect((await p.run('representation.hide', { target: 'polymer' })).changed).toBe(true);
    expect(last()).toBe(1);
  });

  it('clearing one kind on a target takes what lies in it and cuts what reaches past it', async () => {
    const ALA = '(sel.atom.res (= atom.resname ALA))';
    await p.run('representation.color', { target: 'polymer', color: 'red' });
    await p.run('representation.color', { target: ALA, color: 'blue' });
    await p.run('representation.color', { target: 'polymer', color: 'lime', types: ['spacefill'] });
    await p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5 });
    const steps = p.models.history.steps.value.length;
    await p.run('representation.clear-layers', { target: ALA, kind: 'color', types: ['cartoon'] });
    expect(p.models.history.steps.value).toHaveLength(steps + 1);
    expect(layers().map((l) => l.value)).toEqual([0xff0000, 0x0000ff, 0x00ff00, 0.5, 'clear']);
    await p.run('representation.clear-layers', { target: ALA, kind: 'color' });
    expect(layers().map((l) => l.value)).toEqual([0xff0000, 0x00ff00, 0.5, 'clear']);
    expect((await p.run('representation.clear-layers', { target: 'ligand', kind: 'color' })).changed).toBe(false);
    await p.run('representation.clear-layers', { target: 'all', kind: 'color' });
    expect(layers().map((l) => l.value)).toEqual([0.5]);
  });

  it('a layer over a target that matches nothing stays, marked (EC-313); a bad value is refused', async () => {
    await p.run('representation.color', { target: '(sel.atom.res (= atom.resname XYZ))', color: 'red' });
    expect(layers().map((l) => l.matches)).toEqual(['nothing']);
    await expect(p.run('representation.color', { target: 'polymer', color: 'not-a-color' })).rejects.toMatchObject({
      code: 'struct.layer.bad-value',
    });
    await expect(
      p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 2 }),
    ).rejects.toMatchObject({ code: 'struct.layer.bad-value' });
    await expect(p.run('representation.remove-layer', { ref: `${one.structure}/looks/l9` })).rejects.toMatchObject({
      code: 'struct.layer.not-found',
    });
  });

  it('a representation added later gets the layers compiled onto it, in the same step (re-resolution)', async () => {
    await p.run('representation.color', { target: 'all', color: 0x123456 });
    const before = tree();
    const steps = p.models.history.steps.value.length;
    await p.run('representation.set', { target: `@${one.polymer}`, type: 'spacefill' });
    const spacefill = p.models.scene.children(one.polymer).value.find((n) => n.id !== one.cartoon)!;
    expect(compiled(spacefill.id)).toEqual([
      { kind: 'overpaint-structure-representation-3d-from-bundle', values: [0x123456] },
    ]);
    // the compile was the run's own: one step, and one undo takes both back
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });

  it('a structure switch re-resolves its layers onto the new structure', async () => {
    await p.run('representation.color', { target: 'polymer', color: 0x00ffff });
    const before = (p.engine.state.data.tree.children.get(one.cartoon)!.first() as string) ?? '';
    const bundle = () =>
      JSON.stringify(
        (p.engine.state.data.cells.get(before)!.transform.params as { layers: { bundle: unknown }[] }).layers[0].bundle,
      );
    const old = bundle();
    await p.run('structure.set-symmetry', {
      structure: one.structure,
      symmetry: 'symmetry-mates',
      params: { radius: 5 },
    });
    await p.settle();
    expect(bundle()).not.toBe(old);
    expect(layers().map((l) => l.matches)).toEqual(['some']);
  });

  it('many layers warn, never refuse (config.themes.layers.maxPerStructure)', async () => {
    const q = await sceneTestPlugin({ config: { themes: { layers: { maxPerStructure: 1 } } } });
    try {
      await load1cbs(q.engine);
      await q.run('representation.color', { target: 'polymer', color: 'red' });
      await q.run('representation.color', { target: 'ligand', color: 'blue' });
      expect(q.plugin.issues.value.map((i) => i.code)).toContain('struct.layer.many');
    } finally {
      await q.dispose();
    }
  });
});
