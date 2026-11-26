/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { changedPath, SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { defaultPlugin, load1cbs } from './fixture.js';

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
let ran: { id: string; args: Record<string, unknown> }[] = [];
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  await plugin.commands.run('scene.inspect', { node: null });
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);

function make() {
  model = new SceneInspectorModel({
    plugin,
    run: (id, args = {}) => {
      ran.push({ id, args: args as Record<string, unknown> });
      return run(id, args);
    },
  });
  return model;
}

async function inspectCartoon() {
  await load1cbs(plugin);
  const cartoon = [...allNodes()].find((n) => n.kind === 'representation' && /cartoon/i.test(n.label))!;
  await run('scene.inspect', { node: cartoon.id });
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
    expect(i.quick!.values.value).toMatchObject({ opacity: 100 });
  });

  it('F-REPR-1, EC-38: a type from the strip runs representation.update at type.name; the same form follows', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    i.setType('spacefill');
    await plugin.settle();
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: id, path: 'type.name', value: 'spacefill' },
    });
    expect(m.current.value).toBe(i);
    expect(i.type.value).toBe('spacefill');
    expect((i.form!.values.value.type as { name: string }).name).toBe('spacefill');
  });

  it('F-REPR-3: opacity in percent, as alpha by its path', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    i.quick!.setAt('opacity', 40);
    await plugin.settle();
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: id, path: 'type.params.alpha', value: 0.4 },
    });
    expect((plugin.models.inspected.value!.params as any).type.params.alpha).toBe(0.4);
  });

  it('the full form: an edit runs the changed path only', async () => {
    const m = make();
    const id = await inspectCartoon();
    const form = m.current.value!.form!;
    const type = form.values.value.type as { name: string; params: Record<string, unknown> };
    form.setAt('type', { ...type, params: { ...type.params, alpha: 0.7 } });
    await plugin.settle();
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: id, path: 'type.params.alpha', value: 0.7 },
    });
  });

  it('EC-42: a change from elsewhere waits while the person edits, then lands', async () => {
    const m = make();
    const id = await inspectCartoon();
    const i = m.current.value!;
    i.setEditing(true);
    await run('representation.update', { ref: id, path: 'type.params.alpha', value: 0.3 });
    await plugin.settle();
    expect(i.quick!.values.value).toMatchObject({ opacity: 100 });
    i.setEditing(false);
    expect(i.quick!.values.value).toMatchObject({ opacity: 30 });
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
    await plugin.settle();
    expect(ran.at(-1)).toEqual({
      id: 'representation.update',
      args: { ref: id, path: 'colorTheme.name', value: 'uniform' },
    });
    expect(i.theme.value).toBe('uniform');
  });

  it('EC-37: the inspected node goes, the inspector closes', async () => {
    const m = make();
    const id = await inspectCartoon();
    await run('representation.remove', { ref: id });
    await plugin.settle();
    expect(m.current.value).toBeUndefined();
  });

  it('a component: its header, no full form; a rename through component.rename', async () => {
    const m = make();
    await load1cbs(plugin);
    const comp = [...allNodes()].find((n) => n.kind === 'component')!;
    await run('scene.inspect', { node: comp.id });
    const i = m.current.value!;
    expect(i.kind).toBe('Component');
    expect(i.form).toBeUndefined();
    i.rename('Protein');
    await plugin.settle();
    expect(ran.at(-1)).toEqual({ id: 'component.rename', args: { ref: comp.id, label: 'Protein' } });
    expect(i.node.value.label).toBe('Protein');
  });
});
