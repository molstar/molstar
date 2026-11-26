/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { FocusKey, FocusOptionsModel } from '../views/scene/scene-focus.js';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// Scene's Focus group (viewer › Scene › Focus), headless: a real plugin. F-FOCUS-*: the group while something can be
// focused (the current structures' ligands and polymer chains, each a `focus.set`), the focused row (Frame again, Keep
// this view, Unfocus), its options in the inspector (`focus.set` of the same target).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneTreeModel | undefined;
let ran: { id: string; args: Record<string, unknown> }[] = [];
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  await plugin.commands.run('focus.clear', {});
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  for (let i = 0; i < 6; i++) await Promise.resolve();
};

const host = {
  get plugin() {
    return plugin;
  },
  run: (id: string, args: object = {}) => {
    ran.push({ id, args: args as Record<string, unknown> });
    return (plugin.commands as unknown as { run(id: string, a: object): Promise<never> }).run(id, args);
  },
};

function make() {
  model = new SceneTreeModel(host);
  return model;
}

const focusRows = (m: SceneTreeModel) => {
  const rows = m.rows.value;
  const at = rows.findIndex((r) => r.key === 'section:focus');
  return at < 0 ? [] : rows.slice(at + 1).filter((r) => r.level === 1);
};
const text = (m: SceneTreeModel, r: SceneRow) => m.label(r).value;

describe("Scene's Focus group", () => {
  it('nothing loaded: no Focus group', () => {
    const m = make();
    expect(m.rows.value.some((r) => r.key === 'section:focus')).toBe(false);
  });

  it("loaded: the group offers the structure's ligands and polymer chains; nothing focused says so", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const section = m.rows.value.find((r) => r.key === 'section:focus')!;
    expect(m.label(section).value).toBe('Focus');
    expect(m.facts(section).value).toBe('nothing focused');
    const labels = focusRows(m).map((r) => text(m, r));
    expect(labels).toContain('REA');
    expect(labels).toContain('Chain A');
    expect(focusRows(m).some((r) => r.focus === 'current')).toBe(false);
  });

  it('an offer focuses its target; the focused row comes first, named by the offer', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const rea = focusRows(m).find((r) => text(m, r) === 'REA')!;
    m.pick(rea);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { target: rea.offer!.target } });
    expect(plugin.models.focus.current.value).toBeDefined();
    const first = focusRows(m)[0];
    expect(first).toMatchObject({ key: FocusKey, focus: 'current' });
    expect(text(m, first)).toBe('REA');
    expect(m.facts(first).value).toMatch(/Å around/);
    expect(m.menu(first).map((i) => i.id)).toEqual(['frame', 'keep', 'unfocus']);
  });

  it('the focused row picked: its options in the inspector, the camera to it again; Unfocus ends both', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    m.pick(focusRows(m).find((r) => text(m, r) === 'REA')!);
    await tick();
    m.pick(focusRows(m)[0]);
    expect(m.picked.value).toBe(FocusKey);
    expect(ran.at(-1)).toMatchObject({ id: 'camera.frame' });
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'unfocus')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.clear' });
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(focusRows(m).some((r) => r.focus === 'current')).toBe(false);
    expect(m.picked.value).toBeUndefined();
  });

  it('Keep this view runs focus.keep: the focus a component', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    m.pick(focusRows(m).find((r) => text(m, r) === 'REA')!);
    await tick();
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'keep')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.keep' });
    const structure = plugin.models.scene.roots.value[0].id;
    expect(plugin.models.scene.children(structure, 'components').value.some((c) => c.label === 'Focus')).toBe(true);
  });

  it("a focus made elsewhere (the selection's, a click) shows too, named by its target", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const first = focusRows(m)[0];
    expect(first.key).toBe(FocusKey);
    expect(text(m, first)).not.toBe('');
  });

  it("the focus's options: focus.set's own params; a change focuses the same target with it", async () => {
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const options = new FocusOptionsModel(host);
    expect(Object.keys(options.form.params)).toEqual(['surroundings', 'showInteractions', 'dimRest', 'frame']);
    expect(options.form.values.value).toMatchObject({ surroundings: 5 });
    options.form.setAt('surroundings', 8);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { surroundings: 8 } });
    expect(plugin.models.focus.current.value?.options.surroundings).toBe(8);
    options.form.setAt('showInteractions', true);
    await tick();
    expect(plugin.models.focus.current.value?.options).toMatchObject({ surroundings: 8, showInteractions: true });
    options.dispose();
  });
});
