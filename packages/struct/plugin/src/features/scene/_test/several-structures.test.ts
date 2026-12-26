/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SegmentedArray } from '@molstar/graphics/gl/segmented-array';
import type { ValueCell } from '@molstar/core/util/value-cell';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { Model, Structure } from '@molstar/model/model/structure';
import { getColorListFromName } from '@molstar/core/util/color/lists';
import { afterEach, describe, expect, it } from 'vitest';
import { exampleCif, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { type DocumentPlugin, documentPlugin, edited, structure } from '../../mvs/_test/document-kit.js';
import { Bcif, Crn, mvsj } from '../../../_test/cued-assets.js';
import { EngineColorThemes } from '../../look/engine-themes.js';

// Several structures in one scene (plugin › Themes › Several structures): the models, structures and chains go on in
// the palette, as in v5, by a command, a document, an update, a removal and its undo.

const open: { dispose(): Promise<void> }[] = [];
afterEach(async () => {
  for (const p of open.splice(0)) await p.dispose();
});

const Palette = getColorListFromName('many-distinct').list.map((c) => (Array.isArray(c) ? c[0] : c));
/** Which of the palette's colors a cartoon is drawn in, at its first residue (its Cα, a carbon). */
function drawnIn(engine: PluginContext, ref: string) {
  const { repr } = engine.state.data.cells.get(ref)!.obj!.data as {
    repr: { renderObjects: { values: { tColor: ValueCell<{ array: Uint8Array | SegmentedArray<Uint8Array> }> } }[] };
  };
  const { array } = repr.renderObjects[0].values.tColor.ref.value;
  const [r, g, b] = SegmentedArray.is(array) ? array.parts[0].array : array;
  return Palette.indexOf(((r << 16) | (g << 8) | b) as never);
}

const ByCarbon = { name: 'element-symbol', params: { carbonColor: { name: 'chain-id', params: {} } } };

/** (by default a trajectory's frames are a gradient) */
const InPalette = { palette: { name: 'colors', params: { list: { kind: 'set', colors: Palette } } } };

async function scene() {
  const p = await sceneTestPlugin();
  open.push(p);
  for (const name of ['model-index', 'structure-index', 'trajectory-index'])
    p.engine.representation.structure.themes.colorThemeRegistry.add(
      ((await EngineColorThemes[name]()) as { structure: { themes: { color: never[] } } }).structure.themes.color[0],
    );
  return p;
}
async function colorBy(p: SceneTestPlugin, ref: string, theme: string) {
  const colorTheme =
    theme === 'element-symbol' ? ByCarbon : { name: theme, params: theme === 'trajectory-index' ? InPalette : {} };
  await p.engine
    .build()
    .to(ref)
    .update((old: object) => ({ ...old, colorTheme }))
    .commit();
  return drawnIn(p.engine, ref);
}
const crn = (p: SceneTestPlugin) => load1cbs(p.engine, '1crn', exampleCif('1crn.cif'));

describe('several structures', () => {
  it('each goes on in the palette: by carbons, chain, model and structure', async () => {
    const p = await scene();
    const [one, two] = [await load1cbs(p.engine), await crn(p)];
    for (const theme of ['element-symbol', 'chain-id', 'model-index', 'structure-index'])
      expect([theme, await colorBy(p, one.cartoon, theme), await colorBy(p, two.cartoon, theme)]).toEqual([
        theme,
        0,
        1,
      ]);
  });

  it('by trajectory, each model has its frame’s color, whichever structure it is', async () => {
    const p = await scene();
    const cif = exampleCif('1grm_updated.cif');
    const [one, two] = [await load1cbs(p.engine, 'a', cif), await load1cbs(p.engine, 'b', cif)];
    await p.engine
      .build()
      .to(two.model)
      .update((old: object) => ({ ...old, modelIndex: 2 }))
      .commit();
    expect([
      await colorBy(p, one.cartoon, 'trajectory-index'),
      await colorBy(p, two.cartoon, 'trajectory-index'),
    ]).toEqual([0, 2]);
    // another frame of it is the same model of the scene
    expect(await colorBy(p, two.cartoon, 'model-index')).toBe(1);
  });

  it('a removed one leaves the others their colors, drawn anew too, and comes back with its own', async () => {
    const p = await scene();
    const all = [await load1cbs(p.engine), await crn(p), await crn(p)];
    const themes = ['element-symbol', 'model-index', 'structure-index'];
    const of = async (i: number) => {
      const out = [];
      for (const theme of themes) out.push(await colorBy(p, all[i].cartoon, theme));
      return out;
    };
    await p.run('structure.remove', { structure: all[1].structure });
    expect([await of(0), await of(2)]).toEqual([
      [0, 0, 0],
      [2, 2, 2],
    ]);
    await p.run('structure.remove', { structure: all[0].structure });
    expect(await of(2)).toEqual([2, 2, 2]);
    await p.run('history.undo');
    expect([await of(0), await of(2)]).toEqual([
      [0, 0, 0],
      [2, 2, 2],
    ]);
  });

  it('Undo, Redo and a session opened show the colors that were there, whichever come at once', async () => {
    const p = await scene();
    const all = [await load1cbs(p.engine), await crn(p), await crn(p)];
    for (const { cartoon } of all) await colorBy(p, cartoon, 'element-symbol');
    const now = () => all.map(({ cartoon: r }) => (p.engine.state.data.cells.has(r) ? drawnIn(p.engine, r) : -1));
    expect(now()).toEqual([0, 1, 2]);
    await p.run('structure.remove', { structure: all[0].structure });
    await p.run('session.clear', { confirm: true });
    expect(now()).toEqual([-1, -1, -1]);
    await p.run('history.undo');
    expect(now()).toEqual([-1, 1, 2]);
    await p.run('history.redo');
    await p.run('history.undo');
    expect(now()).toEqual([-1, 1, 2]);
    const { data } = await p.run<{ bytes: Uint8Array<ArrayBuffer> }>('session.save');
    await p.run('history.undo');
    expect(now()).toEqual([0, 1, 2]);

    const other = await scene();
    await other.run('session.open', { file: { name: 'a.molx', bytes: data!.bytes }, confirm: true });
    const drawn = [...other.engine.state.data.cells.values()].filter((c) =>
      c.transform.transformer.id.endsWith('structure-representation-3d'),
    );
    expect(drawn.map((c) => drawnIn(other.engine, c.transform.ref))).toEqual([1, 2]);
    // what is loaded then goes on after them
    const next = await crn(other);
    expect(await colorBy(other, next.cartoon, 'element-symbol')).toBe(3);
  });

  it('a view saved here has its colors when it is shown again', async () => {
    const d = await documentPlugin();
    open.push(d.p);
    const { engine } = d.p.host;
    const all = [await load1cbs(engine)];
    for (let i = 0; i < 2; i++) all.push(await load1cbs(engine, '1crn', exampleCif('1crn.cif')));
    for (const { cartoon } of all)
      await d.run('state.update', { ref: cartoon, path: 'colorTheme', params: { name: 'chain-id', params: {} } });
    await d.run('structure.remove', { structure: all[0].structure });
    const now = () => d.cells('structure-representation-3d').map((c) => drawnIn(engine, c.transform.ref));
    expect(now()).toEqual([1, 2]);
    const { key } = (await d.run('snapshot.add')).value as { key: string };
    for (const { structure: s } of all.slice(1)) await d.run('structure.remove', { structure: s });
    expect(now()).toEqual([]);
    await d.p.models.snapshots.apply(key);
    expect(now()).toEqual([1, 2]);
  });

  it('two files dropped together are told apart', async () => {
    const d = await documentPlugin();
    open.push(d.p);
    const files = ['1cbs_updated.cif', '1crn.cif'].map((name) => ({
      name,
      bytes: new TextEncoder().encode(exampleCif(name)),
    }));
    await d.run('data.load-files', { files });
    await d.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
    const polymers = d.cells('structure-representation-3d').filter((c) => c.transform.params.type.name === 'cartoon');
    expect(polymers.map((c) => drawnIn(d.p.host.engine, c.transform.ref))).toEqual([0, 1]);
  });

  it('the legend by chain says the colors drawn', async () => {
    const p = await scene();
    await load1cbs(p.engine);
    const two = await crn(p);
    const theme = p.models.themes.catalog.value.find((t) => t.name === 'chain-id')!;
    expect(theme.legend({ structures: [two.structure] }, {})?.items).toEqual([{ label: 'A', color: Palette[1] }]);
  });

  it('a document’s, as in v5: numbered at the end of the update that loads them, so by what is drawn after it', async () => {
    const d: DocumentPlugin = await documentPlugin();
    open.push(d.p);
    const by = (custom: object) => ({
      kind: 'component',
      params: { selector: 'polymer' },
      children: [
        {
          kind: 'representation',
          params: { type: 'cartoon' },
          children: [{ kind: 'color', params: {}, custom }],
        },
      ],
    });
    const carbons = { molstar_color_theme_name: 'element-symbol', molstar_color_theme_params: ByCarbon.params };
    const drawn = () => d.cells('structure-representation-3d').map((c) => c.transform.ref);
    const document = (custom: object, second = custom) =>
      mvsj(structure(Bcif, [by(custom)], 'one'), structure(Crn, [by(second)], 'two'));
    await d.say(document(carbons));
    const { engine } = d.p.host;
    // (both loaded at once: each drawn from the palette's start)
    expect(drawn().map((r) => drawnIn(engine, r))).toEqual([0, 0]);
    const first = engine.state.data.cells.get(drawn()[0])!.obj;
    await d.say(document(carbons, { molstar_color_theme_name: 'chain-id' }));
    expect(drawn().map((r) => drawnIn(engine, r))).toEqual([0, 1]);
    expect(engine.state.data.cells.get(drawn()[0])!.obj).toBe(first);
    for (const name of ['model-index', 'structure-index']) {
      await d.say(document({ molstar_color_theme_name: name }));
      expect([name, ...drawn().map((r) => drawnIn(engine, r))]).toEqual([name, 0, 1]);
    }
  });

  it('what a document took the place of comes back as it was, and so does the document', async () => {
    const d = await documentPlugin({ file: ['files.test'] });
    open.push(d.p);
    const { engine } = d.p.host;
    const own = [await load1cbs(engine), await load1cbs(engine, '1crn', exampleCif('1crn.cif'))];
    for (const { cartoon } of own)
      await d.run('state.update', { ref: cartoon, path: 'colorTheme', params: { name: 'chain-id', params: {} } });
    const now = () =>
      d.cells('structure-representation-3d').map((c) => (c.obj ? drawnIn(engine, c.transform.ref) : undefined));
    expect(now()).toEqual([0, 1]);
    const chains = {
      kind: 'component',
      params: { selector: 'polymer' },
      children: [
        {
          kind: 'representation',
          params: { type: 'cartoon' },
          children: [{ kind: 'color', params: {}, custom: { molstar_color_theme_name: 'chain-id' } }],
        },
      ],
    };
    const data = mvsj(structure(Bcif, [chains], 'one'), structure(Crn, [chains], 'two'));
    const r = (await d.p.api.data.loadMvs({ data })) as { ok: boolean; message?: string };
    expect([r.ok, r.message]).toEqual([true, expect.anything()]);
    expect(now()).toEqual([0, 0]);
    await d.run('history.undo');
    expect(now()).toEqual([0, 1]);
    await d.run('history.redo');
    expect(now()).toEqual([0, 0]);
    const saved = await d.save();
    await d.run('session.clear', { confirm: true });
    await d.run('history.undo');
    expect(now()).toEqual([0, 0]);

    const other = await documentPlugin({ file: ['files.test'] });
    open.push(other.p);
    await other.run('session.open', { data: new TextDecoder().decode(saved), confirm: true });
    const refs = other.cells('structure-representation-3d').map((c) => c.transform.ref);
    expect(refs.map((ref) => drawnIn(other.p.host.engine, ref))).toEqual([0, 0]);
  });

  it('a story’s steps, as in v5: both of the first one alike, what a later one draws anew in its place', async () => {
    const d = await documentPlugin({ file: ['files.test'] });
    open.push(d.p);
    const { engine } = d.p.host;
    const step = (key: string, name: string) => {
      const chains = {
        kind: 'component',
        params: { selector: 'polymer' },
        children: [
          {
            kind: 'representation',
            params: { type: 'cartoon' },
            children: [{ kind: 'color', params: {}, custom: { molstar_color_theme_name: name } }],
          },
        ],
      };
      const children = [structure(Bcif, [chains]), structure(Crn, [chains])];
      return { metadata: { key, linger_duration_ms: 1000 }, root: { kind: 'root', children } };
    };
    const data = JSON.stringify({
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-12-25T00:00:00Z' },
      snapshots: [step('a', 'chain-id'), step('b', 'model-index'), step('c', 'chain-id')],
    });
    const r = (await d.p.api.data.loadMvs({ data })) as { ok: boolean; message?: string };
    if (!r.ok) throw new Error(r.message);
    const now = () => d.cells('structure-representation-3d').map((c) => drawnIn(engine, c.transform.ref));
    expect(now()).toEqual([0, 0]);
    await d.p.models.snapshots.apply('b');
    expect(now()).toEqual([0, 1]);
    await d.p.models.snapshots.apply('c');
    expect(now()).toEqual([0, 1]);

    // that later one, and the first, back as each was drawn: by an undo and from a session
    const back = async (colors: number[]) => {
      const saved = await d.save();
      await d.run('session.clear', { confirm: true });
      await d.run('history.undo');
      expect(now()).toEqual(colors);
      const other = await documentPlugin({ file: ['files.test'] });
      open.push(other.p);
      await other.run('session.open', { data: new TextDecoder().decode(saved), confirm: true });
      const refs = other.cells('structure-representation-3d').map((c) => c.transform.ref);
      expect(refs.map((ref) => drawnIn(other.p.host.engine, ref))).toEqual(colors);
    };
    await back([0, 1]);
  });

  it('a document built for the scene has its structures apart, those of one load too, and after an undo', async () => {
    const d = await documentPlugin();
    open.push(d.p);
    const { engine } = d.p.host;
    const chains = {
      kind: 'component',
      params: { selector: 'polymer' },
      children: [
        {
          kind: 'representation',
          params: { type: 'cartoon' },
          children: [{ kind: 'color', params: {}, custom: { molstar_color_theme_name: 'chain-id' } }],
        },
      ],
    };
    const data = mvsj(structure(Bcif, [chains], 'one'), structure(Crn, [chains], 'two'));
    await d.say(data, { structuresApart: true });
    const now = () => d.cells('structure-representation-3d').map((c) => drawnIn(engine, c.transform.ref));
    expect(now()).toEqual([0, 1]);
    await d.run('session.clear', { confirm: true });
    await d.run('history.undo');
    expect(now()).toEqual([0, 1]);
    const alone = (await d.p.api.data.loadMvs({ data, structuresApart: true } as never)) as { message?: string };
    expect(alone.message).toContain('structuresApart');
  });

  const cartoonBy = (name: string) => ({
    kind: 'component',
    params: { selector: 'polymer' },
    children: [
      {
        kind: 'representation',
        params: { type: 'cartoon' },
        children: [{ kind: 'color', params: {}, custom: { molstar_color_theme_name: name } }],
      },
    ],
  });
  const bothByChain = () =>
    mvsj(structure(Bcif, [cartoonBy('chain-id')], 'one'), structure(Crn, [cartoonBy('chain-id')], 'two'));
  const cartoons = (d: DocumentPlugin) =>
    d.cells('structure-representation-3d').filter((c) => c.transform.params.type.name === 'cartoon');
  const drawnNow = (d: DocumentPlugin) => cartoons(d).map((c) => drawnIn(d.p.host.engine, c.transform.ref));
  const twoFiles = async (d: DocumentPlugin) => {
    const files = ['1cbs_updated.cif', '1crn.cif'].map((name) => ({
      name,
      bytes: new TextEncoder().encode(exampleCif(name)),
    }));
    await d.run('data.load-files', { files });
    await d.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
  };

  it('steps shown at once, one before the other is there, change nothing of how later loads are told apart', async () => {
    const d = await documentPlugin({ file: ['files.test'] });
    open.push(d.p);
    const step = (key: string) => ({
      metadata: { key, linger_duration_ms: 1000 },
      root: { kind: 'root', children: [structure(Bcif, [cartoonBy('chain-id')])] },
    });
    const data = JSON.stringify({
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-12-25T00:00:00Z' },
      snapshots: [step('a'), step('b')],
    });
    const r = (await d.p.api.data.loadMvs({ data })) as { ok: boolean; message?: string };
    if (!r.ok) throw new Error(r.message);
    await Promise.all([d.p.models.snapshots.apply('b'), d.p.models.snapshots.apply('a')]);
    await d.run('session.clear', { confirm: true });
    await twoFiles(d);
    expect(drawnNow(d)).toEqual([0, 1]);
    await d.run('session.clear', { confirm: true });
    await d.run('history.undo');
    expect(drawnNow(d)).toEqual([0, 1]);
  });

  it('a structure made again by a preset keeps its place', async () => {
    const p = await scene();
    const [one] = [await load1cbs(p.engine), await crn(p)];
    await p.run('structure.apply-hierarchy', { structure: one.structure, preset: 'default' });
    const { cells } = p.engine.state.data;
    const roots = [...cells.values()].flatMap(({ obj }) =>
      PluginStateObject.Molecule.Structure.is(obj) && !obj.data.parent ? [obj.data] : [],
    );
    // (a decorator's is its root's again)
    expect(new Set(roots.map((s) => Structure.Index.get(s).value))).toEqual(new Set([0, 1]));
    await p.run('history.undo');
    expect(Structure.Index.get(cells.get(one.structure)!.obj!.data).value).toBe(0);
  });

  it('a document’s session that says no places opens as the document does; false ones are ignored', async () => {
    const d = await documentPlugin({ file: ['files.test'] });
    open.push(d.p);
    await d.say(bothByChain());
    expect(drawnNow(d)).toEqual([0, 0]);
    const reopened = async (session: Uint8Array) => {
      const other = await documentPlugin({ file: ['files.test'] });
      open.push(other.p);
      await other.run('session.open', { data: new TextDecoder().decode(session), confirm: true });
      return drawnNow(other);
    };
    const saved = await d.save();
    const without = JSON.parse(new TextDecoder().decode(saved)) as { children: { kind: string }[] };
    without.children = without.children.filter((n) => n.kind !== 'palette-places');
    expect(await reopened(new TextEncoder().encode(JSON.stringify(without)))).toEqual([0, 0]);

    // apart, and so said: not taken for one of before
    const apart = await documentPlugin();
    open.push(apart.p);
    await apart.say(bothByChain(), { structuresApart: true });
    const own = await apart.save();
    expect(await reopened(own)).toEqual([0, 1]);
    const bad = [{ index: -1 }, { index: 1e12 }, 'x', null, { index: 0, offset: { auth: 'a', label: 0 } }];
    let i = 0;
    const wrong = edited(own, (n) => {
      if (n.kind === 'place') n.params = { place: bad[i++ % bad.length] };
    });
    expect(i).toBeGreaterThan(3);
    expect(await reopened(wrong)).toEqual([0, 1]);
  });

  it('a superposition that moves one, and a color of a person’s own, are kept as they are', async () => {
    const d = await documentPlugin();
    open.push(d.p);
    const { engine } = d.p.host;
    const all = [await load1cbs(engine, 'a'), await load1cbs(engine, 'b')];
    for (const { cartoon } of all)
      await d.run('state.update', { ref: cartoon, path: 'colorTheme', params: { name: 'chain-id', params: {} } });
    const matrix = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 20, 0, 0, 1];
    await d.run('structure.transform', { structure: all[1].structure, matrix });
    const r = await d.run('superposition.by-chains', { reference: all[0].structure });
    expect(r.value).toMatchObject({ results: [{ structure: all[1].structure, moved: true }] });
    expect(drawnNow(d)).toEqual([0, 1]);

    const uniform = { name: 'uniform', params: { value: 0x123456 } };
    await d.run('state.update', { ref: all[1].cartoon, path: 'colorTheme', params: uniform });
    // (one color for all is no texture)
    const own = () => {
      const { repr } = engine.state.data.cells.get(all[1].cartoon)!.obj!.data as {
        repr: { renderObjects: { values: { dColorType: ValueCell<string>; uColor: ValueCell<number[]> } }[] };
      };
      const { dColorType, uColor } = repr.renderObjects[0].values;
      return [dColorType.ref.value, ...uColor.ref.value];
    };
    const drawn = own();
    expect(drawn[0]).toBe('uniform');
    await d.run('session.clear', { confirm: true });
    await d.run('history.undo');
    expect(drawnIn(engine, all[0].cartoon)).toBe(0);
    expect(own()).toEqual(drawn);
  });

  it('a trajectory of an `.xtc` keeps its place at every frame', async () => {
    const d = await documentPlugin();
    open.push(d.p);
    await twoFiles(d);
    const atom = (i: number, name: string, seq: number) =>
      `ATOM  ${`${i}`.padStart(5)}  ${name.padEnd(3)} GLY A${`${seq}`.padStart(4)}    ${`${i}.000`.padStart(8)}   0.000   0.000  1.00  0.00           ${name[0]}`;
    const pdb = [1, 2].flatMap((seq) => ['N', 'CA', 'C', 'O'].map((n, i) => atom((seq - 1) * 4 + i + 1, n, seq)));
    const bytes = new TextEncoder().encode([...pdb, 'END'].join('\n'));
    const loaded = await d.p.api.data.loadTrajectory({
      model: { file: { name: 'm.pdb', bytes } },
      coordinates: { file: { name: 'm.xtc', bytes: xtc(3, 8) } },
    });
    if (!loaded.ok) throw new Error(loaded.message);
    const [structure] = (loaded.value as { structures: string[] }).structures;
    const place = () => {
      const s = d.data.cells.get(structure)!.obj!.data as Structure;
      return [Structure.Index.get(s).value, Model.Index.get(s.models[0]).value, s.models[0]];
    };
    const first = place();
    expect(first.slice(0, 2)).toEqual([2, 2]);
    await d.run('trajectory.set-frame', { structure, frame: 1 });
    const second = place();
    expect(second.slice(0, 2)).toEqual([2, 2]);
    expect(second[2]).not.toBe(first[2]);
  });
});

/** Frames of a few atoms, as GROMACS writes them: not compressed. */
function xtc(frames: number, atoms: number) {
  const size = 56 + atoms * 12;
  const bytes = new Uint8Array(frames * size);
  const view = new DataView(bytes.buffer);
  for (let f = 0; f < frames; f++) {
    const at = f * size;
    view.setInt32(at, 1995);
    view.setInt32(at + 4, atoms);
    view.setInt32(at + 8, f);
    view.setFloat32(at + 12, f);
    view.setInt32(at + 52, atoms);
    for (let i = 0; i < atoms; i++) view.setFloat32(at + 56 + i * 12, i / 10 + f);
  }
  return bytes;
}
