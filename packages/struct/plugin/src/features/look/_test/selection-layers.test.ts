/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A style layer made from the live selection (plugin › Themes › Layers): each structure holds its own part, never
// another structure's; scattered atoms past `maxRanges` (EC-274) still color, as their atoms' expression.

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection],
    config: { component: { fromSelection: { maxRanges: 1 } } },
  });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
});

/** The engine's overpaint cells under a representation: their colors. */
const colors = (repr: string) =>
  [...(p.engine.state.data.tree.children.get(repr)?.values() ?? [])].flatMap((c) =>
    ((p.engine.state.data.cells.get(c)!.transform.params as { layers?: { color?: number }[] }).layers ?? []).map(
      (l) => l.color,
    ),
  );

describe('a layer of the live selection', () => {
  it('a list of places in two structures is told as itself, whatever is selected', async () => {
    const [a, b] = [await load1cbs(p.engine), await load1cbs(p.engine)];
    await p.settle();
    const target = [
      { chain: 'A', residue: 111, structure: a.structure },
      { chain: 'A', residue: 120, structure: b.structure },
    ];
    const color = async () => (await p.run('representation.color', { target, color: 0xff0000 })).message;
    const said = await color();
    expect(said).toMatch(/^Colored .*111.*120.*atoms/);
    await p.run('selection.set', { target: { structures: [a.structure], select: { address: 'A:45' } } });
    await p.run('representation.clear-layers', { target });
    expect(await color()).toBe(said);
  });

  it('the status names what was styled: the selection’s words, else what the target came to', async () => {
    const one = await load1cbs(p.engine);
    await p.settle();
    await p.run('selection.set', { target: { structures: [one.structure], select: { address: 'A:10' } } });
    expect((await p.run('representation.color', { target: 'selection', color: 0x0000ff })).message).toBe(
      'Colored ILE 10 A (8 atoms)',
    );
    await p.run('selection.set', { target: { structures: [one.structure], select: { address: 'A:10-12' } } });
    const r = await p.run('representation.add-layer', { target: 'selection', kind: 'transparency', value: 0.5 });
    expect(r.message).toBe('Added transparency to A 10–12 · 3 residues');
    await p.run('selection.set', {
      target: { structures: [one.structure], select: { address: 'A:12.CA' } },
      granularity: 'element',
    });
    expect((await p.run('representation.color', { target: 'selection', color: 0xff0000 })).message).toBe(
      'Colored SER 12 A · atom CA',
    );
    // picked by atom (the element level): two atoms of one residue are its atoms, not the residue
    await p.run('selection.set-granularity', { level: 'element' });
    await p.run('selection.set', { target: { structures: [one.structure], select: { address: 'A:12.CA' } } });
    await p.run('selection.add', { target: { structures: [one.structure], select: { address: 'A:12.CB' } } });
    expect((await p.run('representation.color', { target: 'selection', color: 0x00ff00 })).message).toBe(
      'Colored SER 12 A · 2 atoms',
    );
    await p.run('selection.set-granularity', { level: 'residue' });
    await p.run('selection.set-mode', { mode: 'interact' });
    // a target that is not the selection: what it came to
    expect(
      (
        await p.run('representation.color', {
          target: { structures: [one.structure], select: { all: true } },
          color: 0xff0000,
        })
      ).message,
    ).toBe('Colored all, 1213 atoms, in 1CBS');
  });

  it('EC-274: scattered atoms past maxRanges color (their atoms as an expression), never refused', async () => {
    const one = await load1cbs(p.engine);
    await p.settle();
    for (const a of ['A:1.CA', 'A:5.CA', 'A:9.CA']) await p.run('selection.add', { target: a, granularity: 'element' });
    const r = await p.run('representation.color', { target: 'selection', color: 0xff0000 });
    expect(r.changed).toBe(true);
    const [layer] = p.models.looks.layers(one.structure).value;
    expect(layer.target.select).toHaveProperty('expression');
    expect(layer.matches).toBe('some');
    expect(colors(one.cartoon)).toEqual([0xff0000]);
  });

  it('two copies of 1CBS, a selection in A: only A is colored', async () => {
    const a = await load1cbs(p.engine, 'a');
    const b = await load1cbs(p.engine, 'b');
    await p.settle();
    await p.run('selection.set', { target: { structures: [a.structure], select: { address: 'A:10-17' } } });
    await p.run('representation.color', { target: 'selection', color: 0x00ff00 });
    expect(p.models.looks.layers(a.structure).value).toHaveLength(1);
    expect(p.models.looks.layers(b.structure).value).toHaveLength(0);
    expect(colors(a.cartoon)).toEqual([0x00ff00]);
    expect(colors(b.cartoon)).toEqual([]);
    // a selection in both: one layer per structure, each its own part, one step
    const steps = p.models.history.steps.value.length;
    await p.run('selection.set', { target: { structures: [b.structure], select: { address: 'A:20-22' } } });
    await p.run('selection.add', { target: { structures: [a.structure], select: { address: 'A:30' } } });
    await p.run('representation.color', { target: 'selection', color: 0x0000ff });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const own = (s: string) => p.models.looks.layers(s).value.at(-1)!.target;
    expect(own(a.structure)).not.toEqual(own(b.structure));
  });
});

describe('a layer of a text only the target reader reads', () => {
  it.each([
    ['chain A and resi 45-60', 129],
    ['A:45-60', 129],
    ['resn LYS', 117],
    ['1cbs and resi 45', 9],
    ['organic around 5', 76],
    ['backbone', 549],
    // read from what is computed: attached first, also by the first command after a load
    ['helix', 169],
    ['sheet', 624],
    ['ss H', 169],
    ['(sel.atom.atom-groups :residue-test (= atom.auth_seq_id 45))', 9],
  ])('%s: colored, held compiled, colored again after an update, cleared by the same text', async (target, atoms) => {
    const one = await load1cbs(p.engine);
    await p.settle();
    const layer = () => p.models.looks.layers(one.structure).value;
    expect((await p.run('representation.color', { target, color: 0xff0000 })).changed).toBe(true);
    expect(layer().map((l) => l.matches)).toEqual(['some']);
    const select = layer()[0].target.select;
    expect(p.plugin.targets.resolve({ select } as never).count.atoms).toBe(atoms);
    expect('address' in select).toBe(false);
    // compiled again without the reader, beside another layer
    await p.run('representation.color', { target: 'polymer', color: 0x00ff00, types: ['cartoon'] });
    await p.settle();
    expect(layer().length).toBe(2);
    // the same place again replaces
    expect((await p.run('representation.color', { target, color: 0x0000ff })).changed).toBe(true);
    expect(layer().length).toBe(2);
    await p.run('representation.clear-layers', { target });
    expect(layer().length).toBe(1);
  });

  it('a component made from such text: colored by its node, its theme set by the text and by a keyword', async () => {
    const one = await load1cbs(p.engine);
    await p.settle();
    await p.run('representation.set', { target: 'resi 45-60', type: 'ball-and-stick' });
    await p.settle();
    const made = p.models.scene.children(one.structure, 'components').value.at(-1)!;
    expect(
      (await p.run('representation.color', { target: { select: { node: made.id } }, color: 0xff0000 })).changed,
    ).toBe(true);
    expect(p.models.looks.layers(one.structure).value.map((l) => l.matches)).toEqual(['some']);
    for (const target of ['resi 45-60', 'polymer']) {
      expect((await p.run('representation.color-by', { target, theme: 'sequence-id' })).changed).toBe(true);
    }
  });
});
