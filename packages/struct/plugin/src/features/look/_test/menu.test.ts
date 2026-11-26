/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Look } from '../index.js';
import { LookMenu } from '../menu.js';
import { PresetLooks, thumbnailOf } from '../thumbnails.js';

// The look's menu (plugin › Presets › Menu): the Preset group's rows with pictures, their hover preview, the mode as
// the group's shared argument, the quick styles, wiggle and every theme of the engine. The full look (the engine's
// presets wrapped) beside the minimal spec's scene.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({
    features: [
      ...sceneFeatures().filter((f) => f.id !== 'look'),
      Look.with({
        presets: [
          {
            id: 'membrane',
            kind: 'representation',
            title: 'Membrane',
            group: 'Extensions',
            adds: true,
            params: () => ({}),
            applies: () => 'No transmembrane region found',
            build: () => ({ nodes: [] }),
          },
        ],
      }),
      LookMenu,
    ],
  });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(async () => {
  p.models.lookMenu.setScope(undefined);
  await clearScene(p.engine);
});

const commands = () => p.plugin.commands;
const row = (id: string) => commands().get(`structure.apply-preset.${id}`);
const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));
const labels = () => p.models.scene.children(one.structure, 'components').value.map((c) => c.label);

/** Rests the menu's highlight on a row for the browse delay, then reads what it previewed and counted. */
async function rest(id: string) {
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
  try {
    commands().children('preset');
    commands().browse(id);
    await vi.advanceTimersByTimeAsync(200);
  } finally {
    vi.useRealTimers();
  }
  return { preview: p.models.lookMenu.preview.value, count: commands().browsing.value?.count };
}

describe('the Preset group (F-STRUCT-5, plugin › Presets › Menu)', () => {
  it('a row per representation preset, in the Preset group, with its thumbnail and description', () => {
    const group = commands().groups.value.find((g) => g.id === 'preset');
    expect(group?.shared).toMatchObject({ name: 'mode', default: 'keep-mine' });
    const ids = p.models.presets.catalog.value.filter((x) => x.kind === 'representation').map((x) => x.id);
    for (const id of ids) {
      const r = row(id);
      expect(r, id).toBeDefined();
      expect(r!.group).toBe('preset');
      expect(r!.description).toBeTruthy();
    }
    // a built-in's picture is painted from its look; a wrapped one says it has no preview
    expect(row('polymer-and-ligand')!.thumbnail).toBe(thumbnailOf(PresetLooks['polymer-and-ligand']));
    expect(row('polymer-and-ligand')!.thumbnail!.startsWith('data:image/svg+xml,')).toBe(true);
    expect(row('polymer-and-ligand')!.category).toBe('Basic');
    expect(row('illustrative')!.description).toContain('no preview');
    expect(row('illustrative')!.preview).toBeUndefined();
    expect(row('atomic-detail')!.preview).toBeDefined();
  });

  it('a preset that does not apply is greyed with its reason (EC-253); one that adds says so', () => {
    expect(commands().blocked(row('membrane')!)).toBe('No transmembrane region found');
    expect(row('membrane')!.description).toContain('Adds');
    expect(commands().blocked(row('atomic-detail')!)).toBeUndefined();
  });

  it('a pure row previews on its rest: a dry run, counted, no step, gone on leave', async () => {
    const before = tree();
    const steps = p.models.history.steps.value.length;
    const { preview, count } = await rest('structure.apply-preset.polymer-and-ligand');
    expect(preview).toMatchObject({ preset: 'polymer-and-ligand', structures: [one.structure], mode: 'keep-mine' });
    expect(preview!.components.map((c) => c.label)).toEqual(['Polymer', 'Ligand', 'Water']);
    expect(preview!.components[0].types).toEqual(['cartoon']);
    // keep-mine: the load's look is the preset's, hidden while the preview shows
    expect(preview!.hides.length).toBeGreaterThan(0);
    expect(count).toBe('3 components');
    commands().browse(undefined);
    expect(p.models.lookMenu.preview.value).toBeUndefined();
    expect(tree()).toBe(before);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('a wrapped row has no preview; a row that does not apply none either', async () => {
    expect((await rest('structure.apply-preset.illustrative')).preview).toBeUndefined();
    expect((await rest('structure.apply-preset.membrane')).preview).toBeUndefined();
    commands().browse(undefined);
  });

  itWithin("the preview's dry run is within config.themes.preview.budgetMs (1CBS)", async (within) => {
    const budget = p.plugin.config.themes.preview.budgetMs;
    const { preview } = await rest('structure.apply-preset.polymer-and-ligand');
    expect(preview!.ms).toBeGreaterThanOrEqual(0);
    // the clock is read in the heavy lane only (best of three: the structure's facts are cached after the first)
    if (isBounded(within)) expect(preview!.ms, `under ${budget} ms`).toBeLessThan(budget);
    commands().browse(undefined);
  });

  it('a row applies its preset in the mode the group holds: one step, the menu scope its target', async () => {
    const before = tree();
    await p.run('component.add', { target: 'water', label: 'Mine' });
    const steps = p.models.history.steps.value.length;
    p.models.lookMenu.setScope(`@${one.structure}`);
    const r = await p.run('structure.apply-preset.polymer-cartoon');
    expect(r.message).toBe('Preset: Polymer cartoon');
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(labels()).toEqual(['Mine', 'Polymer']);
    // the group's mode: Replace all
    commands().setShared('preset', 'replace');
    try {
      await p.run('structure.apply-preset.polymer-and-ligand');
      expect(labels()).toEqual(['Polymer', 'Ligand', 'Water']);
    } finally {
      commands().setShared('preset', 'keep-mine');
    }
    await p.run('history.undo');
    await p.run('history.undo');
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });
});

describe('quick styles (v5’s Default, Illustrative) and Stylized', () => {
  it('a style is the look’s lighting and the canvas’s effects in one step; undone at once; again, unchanged', async () => {
    const look = () => p.models.canvas.look().value;
    const before = { look: look(), steps: p.models.history.steps.value.length };
    const r = await p.run('structure.apply-style.illustrative');
    expect(r.message).toBe('Style: Illustrative');
    expect(look().outline.on).toBe(true);
    expect(look().occlusion.on).toBe(true);
    expect(look().shadow.on).toBe(false);
    expect((await p.run<{ ignoreLight: boolean }>('look.get')).data!.ignoreLight).toBe(true);
    expect(p.models.history.steps.value.length).toBe(before.steps + 1);
    expect((await p.run('structure.apply-style', { style: 'illustrative' })).changed).toBe(false);
    await p.run('structure.apply-style', { style: 'default' });
    expect((await p.run<{ ignoreLight: boolean }>('look.get')).data!.ignoreLight).toBe(false);
    expect(look().outline.on).toBe(before.look.outline.on);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(look()).toEqual(before.look);
    expect(commands().get('structure.apply-style.stylized')?.thumbnail).toMatch(/^data:image\/svg/);
  });
});

describe('wiggle (v5’s Dynamics, Uncertainty, Clear)', () => {
  const wiggleLayers = () => p.models.looks.layers(one.structure).value.filter((l) => l.kind === 'wiggle');
  const animation = async () =>
    (await p.run<{ animation: { wiggleAmplitude: number; wiggleSpeed: number } }>('look.get')).data!.animation;

  it('Dynamics sets the look’s wiggle; Uncertainty bands the B-factors as wiggle layers; Clear takes both', async () => {
    const before = tree();
    await p.run('representation.wiggle', { mode: 'dynamics' });
    expect(await animation()).toMatchObject({ wiggleSpeed: 7, wiggleAmplitude: 1 });
    const steps = p.models.history.steps.value.length;
    await p.run('representation.wiggle', { mode: 'uncertainty' });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect((await animation()).wiggleAmplitude).toBe(0);
    const layers = wiggleLayers();
    expect(layers.length).toBe(8);
    expect(layers.every((l) => typeof l.value === 'number' && l.value > 0 && l.value <= 1)).toBe(true);
    expect(layers.some((l) => l.matches === 'some')).toBe(true);
    // compiled into the engine's wiggle cells
    const cells = [...p.engine.state.data.cells.values()].filter(
      (c) => c.transform.transformer.id === 'ms-plugin.wiggle-structure-representation-3d-from-bundle',
    );
    expect(cells.length).toBeGreaterThan(0);
    await p.run('representation.wiggle', { mode: 'clear' });
    expect(wiggleLayers()).toEqual([]);
    await p.run('history.undo');
    expect(wiggleLayers().length).toBe(8);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });

  it('a wiggle layer is a style layer kind: a value from 0 to 1', async () => {
    await expect(
      p.run('representation.add-layer', { target: 'ligand', kind: 'wiggle', value: 2 }),
    ).rejects.toMatchObject({ code: 'struct.layer.bad-value' });
    await p.run('representation.add-layer', { target: 'ligand', kind: 'wiggle', value: 0.5 });
    expect(wiggleLayers()).toMatchObject([{ kind: 'wiggle', value: 0.5 }]);
  });
});

describe('every color theme (v5’s list)', () => {
  it('look.load-themes registers the engine’s themes and lists them in the catalog', async () => {
    const names = () => p.models.themes.catalog.value.map((t) => t.name);
    expect(names()).not.toContain('hydrophobicity');
    const r = await p.run<{ themes: number }>('look.load-themes');
    for (const n of ['hydrophobicity', 'molecule-type', 'illustrative', 'occupancy', 'partial-charge'])
      expect(names()).toContain(n);
    expect(r.data!.themes).toBe(names().length);
  });
});

describe('the legends of the themes in use (plugin › Themes › Legends)', () => {
  it('one per theme and params of the visible representations, uniform none; again after a change', async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    const legends = () => p.models.lookMenu.legends.value;
    const themes = legends().map((l) => l.theme);
    expect(themes).toContain('element-symbol');
    expect(new Set(themes).size).toBe(themes.length);
    const element = legends().find((l) => l.theme === 'element-symbol')!;
    expect(element.structures).toEqual([one.structure]);
    expect(element.legend.items.length).toBeGreaterThan(0);
    await p.run('representation.color-by', { target: 'all', theme: 'uniform' });
    expect(legends()).toEqual([]);
    await p.run('representation.color-by', { target: 'all', theme: 'chain-id' });
    expect(legends().map((l) => l.theme)).toEqual(['chain-id']);
    expect(legends()[0].label).toBe('Chain Id');
  });
});
