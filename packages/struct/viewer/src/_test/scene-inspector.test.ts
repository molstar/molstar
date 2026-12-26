/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { derive, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { changedPath, NodeInspector, SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { defaultPlugin, load1cbs } from './fixture.js';
import { cachedLegend, hex, themeSwatch } from '../views/looks/swatch.js';

// Scene's inspector model (viewer › Scene › Inspector), headless: a real plugin. F-SCENE-5 (the picked node's form),
// F-REPR-1…3 (type, theme, opacity and size), EC-37 (the node goes), EC-38 (a type change in place), EC-42 (an edit in
// flight wins).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneInspectorModel | undefined;
let ran: { id: string; args: Record<string, unknown>; gesture?: string }[] = [];
/** The tree's picked row, as the view's tree model holds it. */
const picked = new State<string | undefined>(undefined);
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  picked.set(undefined);
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const microtask = () => new Promise<void>((r) => setImmediate(r));

/** The inspector's reads settled (`scene.read-node`, then the node's next version). */
async function read() {
  await plugin.settle();
  for (let k = 0; k < 3; k++) await model?.reading;
}

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);

function make(nodeOf?: ConstructorParameters<typeof SceneInspectorModel>[2]) {
  model = new SceneInspectorModel(
    {
      plugin,
      run: (id, args = {}, options) => {
        ran.push({
          id,
          args: args as Record<string, unknown>,
          ...(options?.gesture ? { gesture: options.gesture } : {}),
        });
        return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
          origin: 'person',
          ...options,
        });
      },
    },
    picked,
    nodeOf,
  );
  return model;
}

async function inspectCartoon() {
  await load1cbs(plugin);
  const cartoon = [...allNodes()].find((n) => n.kind === 'representation' && /cartoon/i.test(n.label))!;
  picked.set(cartoon.id);
  await read();
  return cartoon.id;
}

function* allNodes() {
  const scene = plugin.models.scene;
  const visit = function* (id: string): Generator<ReturnType<typeof scene.get> & object> {
    for (const c of [...scene.children(id).value, ...scene.children(id, 'components').value]) {
      yield c;
      yield* visit(c.id);
    }
  };
  for (const r of scene.roots.value) {
    yield r;
    yield* visit(r.id);
  }
}

describe('the scene inspector', () => {
  it('changedPath: the deepest key two values part at; a mapped name', () => {
    const a = { type: { name: 'cartoon', params: { alpha: 1, q: 'auto' } }, colorTheme: { name: 'x', params: {} } };
    expect(changedPath(a, a)).toBeUndefined();
    expect(changedPath(a, { ...a, type: { ...a.type, params: { ...a.type.params, alpha: 0.5 } } })).toBe(
      'type.params.alpha',
    );
    expect(changedPath(a, { ...a, type: { name: 'spacefill', params: {} } })).toBe('type.name');
  });

  it('nothing inspected: no inspector; a node inspected: its header and full form', async () => {
    const m = make();
    expect(m.current.value).toBeUndefined();
    const id = await inspectCartoon();
    const i = m.current.value!;
    expect(i.node.value.id).toBe(id);
    expect(i.kind).toBe('Representation');
    expect(Object.keys(i.form!.params)).toEqual(expect.arrayContaining(['type', 'colorTheme', 'sizeTheme']));
    expect(i.type.value).toBe('cartoon');
    expect(i.types.map((t) => t.value)).toEqual(expect.arrayContaining(['cartoon', 'ball-and-stick', 'spacefill']));
    expect(i.quick.value!.values.value).toMatchObject({ opacity: 100 });
  });

  it('F-REPR-1, EC-38, EC-249: a type from the strip switches in place, keeping what carries over (opacity)', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    await run('representation.update', { ref: id, path: 'type.params.alpha', value: 0.5 });
    await read();
    i.setType('spacefill');
    await read();
    expect(ran.at(-1)).toMatchObject({
      id: 'representation.update',
      args: { ref: id, path: 'type', value: { name: 'spacefill', params: { alpha: 0.5 } } },
    });
    expect(await readAlpha(id)).toBe(0.5);
    expect(i.quick.value!.values.value).toMatchObject({ opacity: 50 });
    expect(m.current.value).toBe(i);
    expect(i.type.value).toBe('spacefill');
    expect((i.form!.values.value.type as { name: string }).name).toBe('spacefill');
  });

  it('the strip offers the surfaces too, before they are registered, and a press switches to one; the form follows the new definition (viewer › Scene › Inspector, ui › Views: late parts read now)', async () => {
    type Mapped = PD.Mapped<PD.NamedParams>;
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    expect(i.types.map((t) => t.value)).toEqual([
      'cartoon',
      'ball-and-stick',
      'spacefill',
      'molecular-surface',
      'gaussian-surface',
    ]);
    expect(i.types.at(-1)?.label).toBe('Gaussian Surface');
    // the full form's Type and Color theme list the catalog, the unloaded ones too
    const options = (k: string) => (i.form!.params[k] as Mapped).select.options.map(([v]) => v);
    expect(options('type')).toEqual(expect.arrayContaining(['gaussian-surface', 'putty', 'backbone', 'point']));
    expect(options('colorTheme')).toEqual(expect.arrayContaining(['residue-name', 'polymer-id', 'hydrophobicity']));
    i.setType('gaussian-surface');
    await read();
    await plugin.settle();
    await read();
    expect(ran.at(-1)).toMatchObject({ id: 'representation.update', args: { ref: id } });
    // a new definition (the type loaded): a new form, its case the type's own params, the type in its list
    const next = m.current.value!;
    expect(next).not.toBe(i);
    expect(next.type.value).toBe('gaussian-surface');
    const type = next.form!.params.type as Mapped;
    expect(type.select.options.map(([v]) => v)).toContain('gaussian-surface');
    expect(Object.keys((type.map('gaussian-surface') as PD.Group<PD.Params>).params)).toContain('sizeFactor');
    expect((next.form!.values.value.type as { name: string }).name).toBe('gaussian-surface');
  });

  // the types the default spec registers at start (a surface's comes with its chunk)
  for (const type of ['spacefill', 'ball-and-stick']) {
    it(`a switch from the cartoon to ${type} draws as Show as ${type} does (its own scale, never the cartoon's)`, async () => {
      const m = make();
      const id = await inspectCartoon();
      const i = m.current.value!;
      i.setType(type);
      await read();
      const engine = (
        plugin as unknown as {
          host: {
            engine: { state: { data: { cells: Map<string, { transform: { params: unknown; parent: string } }> } } };
          };
        }
      ).host.engine;
      const cells = engine.state.data.cells;
      const typeParams = (ref: string) =>
        (cells.get(ref)!.transform.params as { type: { params: object } }).type.params;
      const switched = typeParams(id);
      // Show as (the selection bar's, `representation.set`) on the ligand: the same type's params
      await run('representation.set', { target: 'ligand', type });
      await plugin.settle();
      const shown = [...cells.entries()].find(
        ([ref, c]) => ref !== id && (c.transform.params as { type?: { name: string } }).type?.name === type,
      )![0];
      expect(switched).toEqual(typeParams(shown));
      if (type === 'spacefill') expect((switched as { sizeFactor: number }).sizeFactor).toBe(1);
    });
  }

  it('a scale changed on purpose carries as a ratio to the old type’s default: cartoon 0.4 (twice) to spacefill 2', async () => {
    const m = make();
    const id = await inspectCartoon();
    const form = m.current.value!.form!;
    const type = form.values.value.type as { name: string; params: Record<string, unknown> };
    expect(type.params.sizeFactor).toBe(0.2);
    form.setAt('type', { ...type, params: { ...type.params, sizeFactor: 0.4 } });
    await read();
    m.current.value!.setType('spacefill');
    await read();
    const r = await run('scene.read-node', { node: id });
    const params = (r as unknown as { value: { params: { type: { name: string; params: { sizeFactor: number } } } } })
      .value.params.type;
    expect(params.name).toBe('spacefill');
    expect(params.params.sizeFactor).toBe(2);
  });

  it('a type switch undone puts the type back as it was: its params deep-equal, its quick section the same rows (Molecular Surface → Gaussian Surface → Undo)', async () => {
    const m = make();
    const id = await inspectCartoon();
    const typeOf = async () =>
      ((await run('scene.read-node', { node: id })) as unknown as { value: { params: { type: unknown } } }).value.params
        .type as { name: string; params: Record<string, unknown> };
    const settled = async () => {
      await read();
      await plugin.settle();
      await read();
    };
    // picked before its chunk loads: read first with no params of its own, then with them all once the update lands
    m.current.value!.setType('molecular-surface');
    await settled();
    const before = await typeOf();
    const rows = Object.keys(m.current.value!.quick.value!.params);
    expect(before.name).toBe('molecular-surface');
    // the quick section has no Size while only the mesh draws (the size factor is the wireframe's line): Opacity only
    expect(rows).toEqual(['opacity']);
    m.current.value!.setType('gaussian-surface');
    await settled();
    expect((await typeOf()).name).toBe('gaussian-surface');
    await run('history.undo');
    await settled();
    expect(await typeOf()).toEqual(before);
    const i = m.current.value!;
    expect(i.type.value).toBe('molecular-surface');
    expect(Object.keys(i.quick.value!.params)).toEqual(rows);
    expect(i.quick.value!.values.value).toEqual({ opacity: 100 });
  });

  it("Molecular Surface's quick Size is its wireframe's line: hidden while only the mesh draws, shown while the wireframe does; the full form keeps its size factor", async () => {
    const m = make();
    const id = await inspectCartoon();
    const settled = async () => {
      await read();
      await plugin.settle();
      await read();
    };
    m.current.value!.setType('molecular-surface');
    await settled();
    const i = () => m.current.value!;
    const rows = () => Object.keys(i().quick.value!.params);
    const setVisuals = async (visuals: string[]) => {
      const type = i().form!.values.value.type as { name: string; params: Record<string, unknown> };
      i().form!.setAt('type', { ...type, params: { ...type.params, visuals } });
      await settled();
    };
    const fullSize = () =>
      Object.keys(
        ((i().form!.params.type as PD.Mapped<PD.NamedParams>).map('molecular-surface') as PD.Group<PD.Params>).params,
      );
    // the mesh only (the default): no Size in the quick section, the size factor still in the full form
    expect(rows()).toEqual(['opacity']);
    expect(fullSize()).toContain('sizeFactor');
    await setVisuals(['molecular-surface-wireframe']);
    expect(rows()).toEqual(['opacity', 'size']);
    await setVisuals(['molecular-surface-mesh', 'molecular-surface-wireframe']);
    expect(rows()).toEqual(['opacity', 'size']);
    // the structure's wireframe visual is sized by the same factor
    await setVisuals(['structure-molecular-surface-wireframe']);
    expect(rows()).toEqual(['opacity', 'size']);
    await setVisuals(['molecular-surface-mesh']);
    expect(rows()).toEqual(['opacity']);
    expect(fullSize()).toContain('sizeFactor');
    // another type's Size is as before
    m.current.value!.setType('spacefill');
    await settled();
    expect(rows()).toEqual(['opacity', 'size']);
    expect(id).toBeTruthy();
  });

  it('F-REPR-3: opacity in percent, as alpha by its path', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    i.quick.value!.setAt('opacity', 40);
    // shown at once in the full form too (one value: the node's `type`)
    expect(
      (
        (await run('scene.read-node', { node: id })) as unknown as {
          value: { params: { type: { params: { alpha: number } } } };
        }
      ).value.params.type.params.alpha,
    ).toBe(0.4);
    await read();
    expect(ran.at(-1)).toMatchObject({
      id: 'representation.update',
      args: { ref: id, path: 'type.params.alpha', value: 0.4 },
    });
    expect(await readAlpha(id)).toBe(0.4);
  });

  it('the full form: an edit runs the changed path only', async () => {
    const m = make();
    const id = await inspectCartoon();
    const form = m.current.value!.form!;
    const type = form.values.value.type as { name: string; params: Record<string, unknown> };
    form.setAt('type', { ...type, params: { ...type.params, alpha: 0.7 } });
    await read();
    expect(ran.at(-1)).toMatchObject({
      id: 'representation.update',
      args: { ref: id, path: 'type.params.alpha', value: 0.7 },
    });
  });

  it('a change from elsewhere lands at once on a row not held; a row held by its press keeps what is being edited', async () => {
    const m = make();
    const id = await inspectCartoon();
    // the inspector read each time: a look that loads on the way is a new definition, so a new inspector (`#read`);
    // under a press it follows in place
    const i = () => m.current.value!;
    await run('representation.update', { ref: id, path: 'type.params.alpha', value: 0.3 });
    await read();
    expect(i().quick.value!.values.value).toMatchObject({ opacity: 30 });
    i().quick.value!.begin('opacity');
    i().quick.value!.setAt('opacity', 60);
    await run('representation.update', { ref: id, path: 'type.params.alpha', value: 0.2 });
    await read();
    expect(i().quick.value!.values.value).toMatchObject({ opacity: 60 });
    i().quick.value!.cancel('opacity');
    await plugin.commands.transactions.idle();
    await read();
    await run('representation.update', { ref: id, path: 'type.params.alpha', value: 1 });
    await read();
    expect(i().quick.value!.values.value).toMatchObject({ opacity: 100 });
  });

  it('F-REPR-2: the swatches list the common themes that apply, painted; a theme runs colorTheme.name', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    for (let k = 0; k < 20 && !i.swatches.value.some((s) => s.colors.length); k++) await plugin.settle();
    const values = i.swatches.value.map((s) => s.value);
    expect(values).toEqual(expect.arrayContaining(['chain-id', 'uniform']));
    expect(i.swatches.value.find((s) => s.value === 'chain-id')!.colors.length).toBeGreaterThan(0);
    i.setTheme('uniform');
    await read();
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: id, path: 'colorTheme.name', value: 'uniform' },
    });
    expect(i.theme.value).toBe('uniform');
  });

  it('the swatches show their theme: element symbol its present elements’ colors as bands, chain ID its chains’', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    const swatch = (v: string) =>
      i.swatches.value.find((s) => s.value === v) as
        | { colors: readonly string[]; bands?: boolean; dot?: boolean }
        | undefined;
    for (let k = 0; k < 20 && !swatch('element-symbol')?.colors.length; k++) await plugin.settle();
    const structure = plugin.models.scene.structureOf(id)!;
    const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;
    const legendOf = (theme: string) =>
      plugin.models.themes.catalog.value
        .find((t) => t.name === theme)!
        .legend({ structures: [structure], drawn: [id] })!;
    // 1CBS: C (its chain's color, the theme's default carbon), N, O, S side by side, never a gradient (a rainbow): the
    // legend's colors for N, O and S, as its legend over the cartoon lists them
    const el = swatch('element-symbol')!;
    expect(el.bands).toBe(true);
    expect(el.colors).toHaveLength(4);
    const table = new Map(legendOf('element-symbol').items.map((it) => [it.label, hex(it.color)]));
    expect(el.colors).toEqual(expect.arrayContaining(['N', 'O', 'S'].map((e) => table.get(e))));
    // chain ID: the drawn chains' colors, as its legend lists them
    expect(new Set(swatch('chain-id')!.colors)).toEqual(new Set(legendOf('chain-id').items.map((it) => hex(it.color))));
    // uniform: the color to set (its dot), painted by the strip with the node's color
    expect(swatch('uniform')!.dot).toBe(true);
  });

  it('a theme’s swatch: a gradient theme its ramp, a theme that needs data its table (never fetched, EC-312)', async () => {
    await load1cbs(plugin);
    const s = plugin.models.scene.current.value[0];
    const seq = await themeSwatch(plugin, s, 'sequence-id');
    expect(seq.bands).toBe(false);
    expect(seq.colors.length).toBeGreaterThan(1);
    const ss = await themeSwatch(plugin, s, 'secondary-structure');
    expect(ss).toMatchObject({ state: 'ready', bands: true });
  });

  it('a rare element is in its band though the strip samples past it (one Zn after 1,001 carbons)', async () => {
    const lines = [
      'data_RARE',
      'loop_',
      ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
        .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
        .map((c) => `_atom_site.${c}`),
    ];
    for (let i = 0; i < 1001; i++)
      lines.push(`ATOM ${i + 1} C CA ALA A 1 ${i + 1} ${i % 30}.0 ${Math.floor(i / 30)}.0 0.0 A ${i + 1} 1`);
    // the strip takes every second atom (1,002 over 512): the Zn, at an odd index, is not in it
    lines.push('HETATM 1002 ZN ZN ZN B 2 . 50.0 50.0 50.0 B 1 1');
    const r = await plugin.api.data.loadData({ data: `${lines.join('\n')}\n`, format: 'mmcif' }, { origin: 'host' });
    expect(r.ok).toBe(true);
    await plugin.settle();
    const s = plugin.models.scene.current.value.at(-1)!;
    const zn = cachedLegend(plugin, s, 'element-symbol')!.items.find((i) => i.label.toUpperCase() === 'ZN')!;
    const sw = await themeSwatch(plugin, s, 'element-symbol');
    expect(sw.bands).toBe(true);
    expect(sw.colors).toContain(hex(zn.color));
  });

  it('a node that draws only a ligand: its swatch is the ligand’s elements, not the structure’s', async () => {
    await load1cbs(plugin);
    const s = plugin.models.scene.current.value[0];
    const ligand = [...allNodes()].find((n) => n.kind === 'component' && /ligand/i.test(n.label))!;
    const repr = plugin.models.scene.children(ligand.id).value[0];
    const sw = await themeSwatch(plugin, s, 'element-symbol', { drawn: [repr.id] });
    const table = new Map(
      cachedLegend(plugin, s, 'element-symbol')!.items.map((i) => [i.label.toUpperCase(), hex(i.color)]),
    );
    // retinoic acid: carbons (by chain) and oxygens; no nitrogen or sulfur of the protein
    expect(sw.colors).toContain(table.get('O'));
    expect(sw.colors).not.toContain(table.get('N'));
    expect(sw.colors).not.toContain(table.get('S'));
    expect(sw.colors).toHaveLength(2);
  });

  it('legends are cached by the data, the theme, its params and the palette', async () => {
    await load1cbs(plugin);
    const s = plugin.models.scene.current.value[0];
    const a = cachedLegend(plugin, s, 'chain-id');
    expect(cachedLegend(plugin, s, 'chain-id')).toBe(a);
    await plugin.commands.run('representation.set-palette', { palette: 'colorblind' } as never);
    expect(cachedLegend(plugin, s, 'chain-id')).not.toBe(a);
  });

  it('EC-37: the inspected node goes, the inspector closes', async () => {
    const m = make();
    const id = await inspectCartoon();
    await run('representation.remove', { ref: id });
    await read();
    expect(m.current.value).toBeUndefined();
  });

  it('EC-37 mid-press: the node removed while the picker is dragged; the press is put back, nothing committed, idle', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    const steps = plugin.models.history.steps.value.length;
    i.beginGesture();
    i.setUniform(0xff0000);
    await read();
    expect(i.editing).toBe(true);
    // the drag's live sends so far are its one step (a gesture's), before the removal
    const live = plugin.models.history.steps.value.length;
    expect(live).toBe(steps + 1);
    await run('representation.remove', { ref: id });
    const sent = ran.length;
    await read();
    expect(m.current.value).toBeUndefined();
    const idle = await Promise.race([
      plugin.commands.transactions.idle().then(() => true),
      new Promise<boolean>((r) => setTimeout(() => r(false), 2000)),
    ]);
    expect(idle).toBe(true);
    // the press was cancelled, not committed: nothing sent to the gone node, no step but the removal; a release heard
    // late ends nothing
    i.endGesture();
    await plugin.settle();
    expect(ran.slice(sent).filter((r) => r.id === 'representation.update')).toEqual([]);
    expect(plugin.models.history.steps.value.length).toBe(live + 1);
    expect(i.editing).toBe(false);
  });

  it('a component: its header, no full form; a rename through component.rename', async () => {
    const m = make();
    await load1cbs(plugin);
    const comp = [...allNodes()].find((n) => n.kind === 'component')!;
    picked.set(comp.id);
    await read();
    const i = m.current.value!;
    expect(i.kind).toBe('Component');
    expect(i.form).toBeUndefined();
    i.rename('Protein');
    await read();
    expect(ran.at(-1)).toEqual({ id: 'component.rename', args: { ref: comp.id, label: 'Protein' } });
    expect(i.node.value.label).toBe('Protein');
  });

  it('bug 1: a slider drag is one transaction: 20 updates are one undo step', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    const steps = plugin.models.history.steps.value.length;
    i.quick.value!.begin('opacity');
    for (let k = 1; k <= 20; k++) i.quick.value!.setAt('opacity', 100 - k);
    await plugin.settle();
    i.quick.value!.commit('opacity');
    await plugin.commands.transactions.idle();
    await read();
    const updates = ran.filter((r) => r.id === 'representation.update');
    expect(updates.every((r) => r.gesture === updates.at(-1)?.gesture)).toBe(true);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect((plugin.models.scene.get(id) && (await readAlpha(id))) as number).toBeCloseTo(0.8);
  });

  it('a read composed under the inspector’s own edits is read again once the last of them ends (A ends, B still open: not yet)', async () => {
    const m = make();
    await inspectCartoon();
    const i = m.current.value!;
    let rereads = 0;
    i.reread = () => rereads++;
    type Mapped = { name: string; params: Record<string, unknown> };
    const a = i.begin('type');
    const b = i.begin('colorTheme');
    a.update({ ...(a.base as Mapped), params: { ...(a.base as Mapped).params, alpha: 0.5 } });
    expect(i.overlaid()).toBe(true);
    // what was read is the overlay's while A and B are open: nothing read yet
    i.readUnderOverlay();
    expect(rereads).toBe(0);
    await a.commit();
    await microtask();
    expect(rereads).toBe(0);
    await b.cancel();
    await microtask();
    expect(rereads).toBe(1);
    // no edit open, no overlay: a read under one that ended meanwhile is read again at once
    i.readUnderOverlay();
    expect(rereads).toBe(2);
  });

  it('the quick section is never made again under an open edit: a size factor that went while Opacity is dragged waits for its release', async () => {
    const m = make();
    await inspectCartoon();
    const i = m.current.value!;
    const first = i.quick.value!;
    expect(Object.keys(first.params)).toEqual(['opacity', 'size']);
    first.begin('opacity');
    first.setAt('opacity', 60);
    await plugin.settle();
    const at = i.inspection;
    const type = (at.params as { type: { name: string; params: Record<string, unknown> } }).type;
    const { sizeFactor: _, ...rest } = type.params;
    i.follow({ ...at, params: { ...(at.params as object), type: { ...type, params: rest } } });
    expect(i.editing).toBe(true);
    expect(i.quick.value).toBe(first);
    first.commit('opacity');
    await plugin.commands.transactions.idle();
    await read();
    // released: made again from what is read now (the node's own params: its size factor back)
    expect(i.quick.value).not.toBe(first);
    expect(Object.keys(i.quick.value!.params)).toEqual(['opacity', 'size']);
  });

  it('EC-37 mid-read: the node goes while it is read; the read lands nowhere, no inspector for the removed node', async () => {
    await load1cbs(plugin);
    const cartoon = [...allNodes()].find((n) => n.kind === 'representation' && /cartoon/i.test(n.label))!;
    const node = new State<ReturnType<typeof plugin.models.scene.get>>(plugin.models.scene.get(cartoon.id));
    const m = make(() => node as never);
    picked.set(cartoon.id);
    // the read is in flight; the node goes before it lands
    node.set(undefined);
    expect(m.current.value).toBeUndefined();
    await m.reading;
    await read();
    expect(m.current.value).toBeUndefined();
  });

  it('bug 2: the quick section follows the type: Cartoon → Ball & Stick → Cartoon, made again (Size only with a size factor; the default plugin registers no surface type)', async () => {
    const m = make();
    await inspectCartoon();
    // the types' chunks loaded first: a look that loads on the way is a new definition, so a new inspector (`#read`: a
    // new form shape is a new `NodeInspector`); after it, one inspector is held across the switches below
    m.current.value!.setType('ball-and-stick');
    await read();
    m.current.value!.setType('cartoon');
    await read();
    const i = m.current.value!;
    expect(i.type.value).toBe('cartoon');
    const hasSize = () => 'sizeFactor' in (i.inspection.params as any).type.params;
    const first = i.quick.value!;
    expect(Object.keys(first.params)).toEqual(['opacity', 'size']);
    i.setType('ball-and-stick');
    await read();
    // the same inspector, its quick section made again for the new type, Size where it has a size factor
    expect(m.current.value).toBe(i);
    expect(i.type.value).toBe('ball-and-stick');
    const surface = i.quick.value!;
    expect(surface).not.toBe(first);
    expect('size' in surface.params).toBe(hasSize());
    i.setType('cartoon');
    await read();
    expect(m.current.value).toBe(i);
    expect(i.type.value).toBe('cartoon');
    expect(i.quick.value).not.toBe(surface);
    expect(Object.keys(i.quick.value!.params)).toEqual(['opacity', 'size']);
  });

  it('the picker dragged from another theme: one press, one transaction, one step; a pointercancel puts it back', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    const before = i.theme.value;
    expect(before).not.toBe('uniform');
    const steps = plugin.models.history.steps.value.length;
    i.beginGesture();
    // frames apart: the first move's send lands and the inspector reads Uniform before the next
    for (const c of [0xff0000, 0xee0000, 0xdd0000]) {
      i.setUniform(c);
      await read();
    }
    expect(i.theme.value).toBe('uniform');
    i.endGesture();
    await plugin.commands.transactions.idle();
    await read();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(i.theme.value).toBe('uniform');
    const updates = ran.filter((r) => r.id === 'representation.update');
    expect(new Set(updates.map((r) => r.gesture)).size).toBe(1);
    // a cancelled press: nothing kept, no step
    const now = plugin.models.history.steps.value.length;
    i.beginGesture();
    i.setUniform(0x00ff00);
    i.endGesture(true);
    await plugin.commands.transactions.idle();
    await read();
    expect(plugin.models.history.steps.value.length).toBe(now);
    expect((i.inspection.params as any).colorTheme.params.value).toBe(0xdd0000);
    expect(plugin.models.scene.get(id)).toBeDefined();
  });

  it('a second pointer down while a press is open ends the open one first: nothing orphaned, a stale release ends nothing', async () => {
    const m = make();
    await inspectCartoon();
    const i = m.current.value!;
    const steps = plugin.models.history.steps.value.length;
    const first = i.beginGesture();
    i.setUniform(0xff0000);
    await read();
    // the second pointer, before the first's release
    const second = i.beginGesture();
    i.setUniform(0x00ff00);
    await read();
    // the first pointer's release, heard late: the second press stays open
    i.endGesture(false, first);
    expect(i.editing).toBe(true);
    i.endGesture(false, second);
    // ended once: a second end of the same press does nothing
    i.endGesture(false, second);
    const idle = await Promise.race([
      plugin.commands.transactions.idle().then(() => true),
      new Promise<boolean>((r) => setTimeout(() => r(false), 2000)),
    ]);
    expect(idle).toBe(true);
    await read();
    expect(i.editing).toBe(false);
    // one key, the theme's: the second press takes over the first on its way, one step for both (ui commands §4.8)
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect((i.inspection.params as any).colorTheme.params.value).toBe(0x00ff00);
  });

  it('the eye (`models.scene.eyeSpec`): every reader of the node flips in the flush it is pressed, one step', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    const steps = plugin.models.history.steps.value.length;
    const press = (visible: boolean) =>
      void plugin.commands.transactions.edit(
        plugin.models.scene.eyeSpec(id, () => ({
          run: (command, args, o) => {
            ran.push({ id: command, args: args as never });
            return (plugin.commands as never as { run(...a: unknown[]): Promise<never> }).run(command, args, o);
          },
        })),
        visible,
      );
    press(false);
    // before any run ended: the scene's node (the tree's row, the inspector's header) and the inspector's own
    expect(plugin.models.scene.get(id)?.visible).toBe(false);
    expect(i.node.value.visible).toBe(false);
    await plugin.commands.transactions.idle();
    await read();
    expect(ran.at(-1)).toMatchObject({ id: 'scene.set-visibility', args: { node: id, visible: false } });
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    press(true);
    expect(plugin.models.scene.get(id)?.visible).toBe(true);
    await plugin.commands.transactions.idle();
    await read();
  });

  it('an entity row: its header, no form (its eye is its row’s)', async () => {
    await load1cbs(plugin);
    const structure = plugin.models.scene.roots.value[0].id;
    const entities = plugin.models.scene.children(structure, 'entities');
    await plugin.settle();
    const entity = entities.value[0];
    const m = make((id) => derive(entities, (l) => l.find((n) => n.id === id)));
    picked.set(entity.id);
    await read();
    const i = m.current.value!;
    expect(i.kind).toBe('Entity');
    expect(i.form).toBeUndefined();
  });

  it('EC-251: an edit on a page of the full form (past two levels) runs by its full path', async () => {
    await load1cbs(plugin);
    const node = [...allNodes()].find((n) => n.kind === 'representation')!;
    const deep = PD.Group({ two: PD.Group({ three: PD.Group({ c: PD.Numeric(4) }) }) });
    const i = new NodeInspector(
      {
        plugin,
        run: (id, args = {}) => (ran.push({ id, args: args as never }), Promise.resolve({ ok: true } as never)),
      },
      { node, params: { one: { two: { three: { c: 4 } } } }, definition: { one: deep } },
    );
    i.form!.openPage('one/two/three');
    expect(i.form!.pages.value).toEqual(['one/two/three']);
    i.form!.setAt('one/two/three/c', 9);
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: node.id, path: 'one.two.three.c', value: 9 },
    });
    i.dispose();
  });
});

async function readAlpha(id: string) {
  const r = await run('scene.read-node', { node: id });
  return (r as unknown as { value: { params: { type: { params: { alpha: number } } } } }).value.params.type.params
    .alpha;
}

describe('a new definition under an open edit (ui › Views, late parts read now)', () => {
  it('a theme registered elsewhere mid-drag: the form stays until the drag ends, then is made again', async () => {
    const m = make();
    await inspectCartoon();
    const i = m.current.value!;
    const quick = i.quick.value!;
    quick.begin('opacity');
    // every engine theme registered elsewhere (the Styles view's list): the definition's shape changes
    await run('look.load-themes');
    quick.set('opacity' as never, 40 as never);
    await read();
    expect(m.current.value).toBe(i);
    expect(i.editing).toBe(true);
    quick.commit('opacity');
    await read();
    await read();
    // the drag ended: the node read again, its form made from the new definition
    expect(m.current.value).not.toBe(i);
    expect(m.current.value!.editing).toBe(false);
    expect(await readAlpha(m.current.value!.node.value.id)).toBe(0.4);
  });
});
