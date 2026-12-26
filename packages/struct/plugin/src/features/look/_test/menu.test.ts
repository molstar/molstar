/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import {
  clearScene,
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Look } from '../index.js';
import { LookMenu, loadThumbnails, presetPreviewOf } from '../menu.js';
import { appliedQuality, coarseQuality, partOf, type PresetPreviewModel, type PreviewCanvas } from '../preview.js';
import { previewPort } from '../preview-port.js';
import { PresetLooks, thumbnailOf } from '../thumbnails.js';
import { Selection } from '../../selection/index.js';
import { uncertaintyEntries, uncertaintyRange } from '../wiggle.js';
import { hemeCif } from '../../../testing-cifs.js';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { Theme } from '@molstar/graphics/theme/theme';
import { createStructureRepresentationParams } from '@molstar/engine/state/helpers/structure-representation-params';
import { setStructureWiggle } from '@molstar/engine/state/helpers/structure-wiggle';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import type { Representation } from '@molstar/graphics/repr/representation';

// The look's menu (plugin › Presets › Menu): the Preset group's rows with pictures, their hover preview, the mode as
// the group's shared argument, the quick styles, wiggle and every theme of the engine. The full look (the engine's
// presets wrapped) beside the minimal spec's scene.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  // the preview is off by default (a plain command bar): its tests opt in
  p = await sceneTestPlugin({
    config: { presets: { preview: true } },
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

describe('the quick rows first (plugin › Presets › Menu)', () => {
  it('Preset opens on the presets, Styles on the quick styles; the other rows below', () => {
    const ids = (g: string) =>
      commands()
        .children(g)
        .commands.map((m) => m.command.id);
    const preset = ids('preset');
    const firstOther = preset.findIndex((id) => !id.startsWith('structure.apply-preset.'));
    expect(firstOther).toBeGreaterThan(0);
    expect(preset.slice(firstOther).some((id) => id.startsWith('structure.apply-preset.'))).toBe(false);
    const styles = ids('styles');
    const quick = styles.filter((id) => id.startsWith('structure.apply-style.'));
    expect(quick.length).toBeGreaterThan(1);
    expect(styles.slice(0, quick.length)).toEqual(quick);
  });
});

describe('the Preset group (F-STRUCT-5, plugin › Presets › Menu)', () => {
  it('a row per representation preset, in the Preset group, with its registry glyph (no thumbnail) and description', async () => {
    const before = row('polymer-and-ligand');
    await loadThumbnails();
    expect(row('polymer-and-ligand')).toBe(before);
    const group = commands().groups.value.find((g) => g.id === 'preset');
    expect(group?.shared).toMatchObject({ name: 'mode', default: 'keep-mine' });
    const ids = p.models.presets.catalog.value.filter((x) => x.kind === 'representation').map((x) => x.id);
    for (const id of ids) {
      const r = row(id);
      expect(r, id).toBeDefined();
      expect(r!.group).toBe('preset');
      expect(r!.description).toBeTruthy();
      // a monochrome glyph of the icon registry, as every command's; no colored thumbnail
      expect(r!.thumbnail, id).toBeUndefined();
      expect(r!.icon, id).toBeTruthy();
    }
    // the built-ins and the wrapped ones each their own glyph
    expect(
      ['polymer-cartoon', 'atomic-detail', 'molecular-surface', 'illustrative'].map((id) => row(id)!.icon),
    ).toEqual(['cartoon', 'ball-and-stick', 'surface', 'spacefill']);
    // a wrapped one says it has no preview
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
    if (isBounded(within))
      process.stdout.write(`theme preview dry run (1CBS): ${preview!.ms.toFixed(2)} ms of ${budget}\n`);
    if (isBounded(within)) expect(preview!.ms, `under ${budget} ms`).toBeLessThan(budget);
    commands().browse(undefined);
  });

  it('a row applies its preset in the mode the group holds: one step, on the target it is given', async () => {
    const before = tree();
    await p.run('component.add', { target: 'water', label: 'Mine' });
    const steps = p.models.history.steps.value.length;
    const r = await p.run('structure.apply-preset.polymer-cartoon', { target: `@${one.structure}` });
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

describe('the words of the menus', () => {
  it('are a reader’s: no version of ours, no engine, no layer; nothing listed twice', () => {
    const listed = ['preset', 'styles']
      .flatMap((group) => commands().children(group).commands)
      .map(({ command: c }) =>
        [c.title, c.category, typeof c.description === 'string' ? c.description : ''].join(' · '),
      );
    expect(listed.length).toBeGreaterThan(10);
    expect(listed.filter((t) => /\bv5\b|engine|layer|granularity/i.test(t))).toEqual([]);
    expect(new Set(listed).size).toBe(listed.length);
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

describe('quick styles as v5’s', () => {
  const reprParams = (ref: string) =>
    p.engine.state.data.cells.get(ref)!.transform.params as { type: { params: { ignoreLight?: boolean } } };

  it('Default resets a representation’s own ignoreLight (v5’s reset); again, unchanged', async () => {
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.ignoreLight', value: true });
    expect(reprParams(one.cartoon).type.params.ignoreLight).toBe(true);
    await p.run('structure.apply-style', { style: 'default' });
    expect(reprParams(one.cartoon).type.params.ignoreLight).toBe(false);
    expect((await p.run('structure.apply-style', { style: 'default' })).changed).toBe(false);
    await p.run('history.undo');
    await p.run('history.undo');
  });

  it('a preset row applies the style applied before again (v5’s quick styles)', async () => {
    await p.run('structure.apply-style', { style: 'illustrative' });
    await p.run('canvas.set', { look: { outline: { on: false } } });
    expect(p.models.canvas.look().value.outline.on).toBe(false);
    await p.run('structure.apply-preset.polymer-cartoon');
    expect(p.models.canvas.look().value.outline.on).toBe(true);
    await p.run('structure.apply-style', { style: 'default' });
    for (let i = 0; i < 5; i++) await p.run('history.undo');
  });
});

describe('wiggle (v5’s Dynamics, Uncertainty, Clear)', () => {
  const wiggleLayers = () => p.models.looks.layers(one.structure).value.filter((l) => l.kind === 'wiggle');
  const animation = async () =>
    (await p.run<{ animation: { wiggleAmplitude: number; wiggleSpeed: number } }>('look.get')).data!.animation;

  const wiggleCells = () =>
    [...p.engine.state.data.cells.values()].filter(
      (c) => c.transform.transformer.id === 'ms-plugin.wiggle-structure-representation-3d-from-bundle',
    );

  it('Dynamics sets the look’s wiggle; Uncertainty a wiggle layer of its levels (v5’s); Clear takes both', async () => {
    const before = tree();
    await p.run('representation.wiggle', { mode: 'dynamics' });
    expect(await animation()).toMatchObject({ wiggleSpeed: 7, wiggleAmplitude: 1 });
    const steps = p.models.history.steps.value.length;
    await p.run('representation.wiggle', { mode: 'uncertainty' });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect((await animation()).wiggleAmplitude).toBe(0);
    expect(wiggleLayers()).toMatchObject([{ kind: 'wiggle', value: { uncertainty: 1 }, matches: 'some' }]);
    // compiled into the engine's wiggle cells: one entry per level, as v5's (at most 256)
    const cells = wiggleCells();
    expect(cells.length).toBeGreaterThan(0);
    const entries = (cells[0].transform.params as { layers: { value: number }[] }).layers;
    expect(entries.length).toBeGreaterThan(8);
    expect(entries.length).toBeLessThanOrEqual(256);
    expect(Math.max(...entries.map((e) => e.value))).toBe(1);
    await p.run('representation.wiggle', { mode: 'clear' });
    expect(wiggleLayers()).toEqual([]);
    await p.run('history.undo');
    expect(wiggleLayers().length).toBe(1);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });

  it('one the engine’s own controls made (v5’s) is seen, and Clear takes it, one step', async () => {
    const { hierarchy } = p.engine.managers.structure;
    const { components } = hierarchy.current.structures.find((s) => s.cell.transform.ref === one.structure)!;
    await setStructureWiggle(p.engine, components, 0.5, async (s) => Structure.toStructureElementLoci(s));
    expect(wiggleCells().length).toBeGreaterThan(0);
    expect(p.models.looks.wiggles.value).toBe(true);
    await p.run('representation.wiggle', { mode: 'clear' });
    expect(wiggleCells()).toEqual([]);
    expect(p.models.looks.wiggles.value).toBe(false);
    await p.run('history.undo');
    expect(p.models.looks.wiggles.value).toBe(true);
    await p.run('representation.wiggle', { mode: 'clear' });
  });

  it('on its target’s structures only: Uncertainty on @A leaves B still', async () => {
    const b = await load1cbs(p.engine, '1cbs-b');
    await p.run('representation.add-layer', { target: `@${b.structure}`, kind: 'wiggle', value: 0.5 });
    const bLayers = () => p.models.looks.layers(b.structure).value;
    const kept = bLayers();
    await p.run('representation.wiggle', { mode: 'uncertainty', target: `@${one.structure}` });
    expect(wiggleLayers()).toMatchObject([{ value: { uncertainty: 1 } }]);
    expect(bLayers()).toEqual(kept);
    await p.run('representation.wiggle', { mode: 'clear', target: `@${one.structure}` });
    expect(bLayers()).toEqual(kept);
  });

  it('with no target and a selection in one of two: the structure that has it', async () => {
    const q = await sceneTestPlugin({ features: [...sceneFeatures(), LookMenu, Selection] });
    const [a, b] = [await load1cbs(q.engine), await load1cbs(q.engine, '1cbs-b')];
    await q.settle();
    await q.run('selection.set', { target: `@${a.structure}` });
    await q.run('representation.wiggle', { mode: 'dynamics' });
    expect(q.models.looks.layers(a.structure).value).toMatchObject([{ kind: 'wiggle', value: 1 }]);
    expect(q.models.looks.layers(b.structure).value).toEqual([]);
    await q.dispose();
  });

  it('on a component or a representation: that alone, by its name; what wiggled before goes on', async () => {
    const reprs = () =>
      p.models.scene.children(one.structure, 'components').value.flatMap((c) =>
        p.models.scene
          .children(c.id)
          .value.filter((n) => n.kind === 'representation')
          .map((r) => ({ component: c, repr: r.id })),
      );
    const other = await load1cbs(p.engine);
    await p.plugin.settle();
    const first = reprs().find((r) => r.component.label)!;
    const wiggling = () => wiggleCells().map((c) => c.transform.parent);
    await p.run('representation.wiggle', { mode: 'dynamics', target: `@${first.component.id}` });
    expect((await animation()).wiggleAmplitude).toBe(0);
    expect(wiggling()).toEqual([first.repr]);
    await p.plugin.settle();
    expect(p.models.history.steps.value.map((x) => [x.label, x.target])).toContainEqual([
      'Wiggle: Dynamics',
      first.component.label,
    ]);
    await p.run('representation.wiggle', { mode: 'clear', target: `@${first.component.id}` });
    expect(wiggleLayers()).toEqual([]);
    // the whole scene wiggling, a part cleared: the rest still does
    await p.run('representation.wiggle', { mode: 'dynamics' });
    await p.run('representation.wiggle', { mode: 'clear', target: `@${first.repr}` });
    expect((await animation()).wiggleAmplitude).toBe(0);
    const amplitude = (ref: string) => {
      const cell = wiggleCells().find((c) => c.transform.parent === ref)!;
      return (cell.transform.params as { layers: { value: number }[] }).layers.at(-1)!.value;
    };
    expect(amplitude(first.repr)).toBe(0);
    const others = p.models.looks.layers(other.structure).value.filter((l) => l.kind === 'wiggle');
    expect(others.map((l) => l.value)).toEqual([1]);
  });

  it('a style on a representation is on it alone', async () => {
    const [c] = p.models.scene.children(one.structure, 'components').value;
    await p.run('representation.set', { target: `@${c.id}`, type: 'ball-and-stick' });
    const reprs = p.models.scene.children(c.id).value.filter((n) => n.kind === 'representation');
    expect(reprs.length).toBeGreaterThan(1);
    await p.run('representation.color', { target: `@${reprs[0].id}`, color: '#ff0000' });
    const painted = [...p.engine.state.data.cells.values()]
      .filter((x) => x.transform.transformer.id === 'ms-plugin.overpaint-structure-representation-3d-from-bundle')
      .map((x) => x.transform.parent);
    expect(painted).toEqual([reprs[0].id]);
  });

  it('a coarse (IHM) structure wiggles by its spheres’ RMSF, normalised on its own', async () => {
    // the fixture's spheres give no RMSF ('.'): each its own here, so the levels have something to spread
    const lines = exampleCif('ihm-coarse-8zzh.cif').split('\n');
    const at = lines.indexOf('_ihm_sphere_obj_site.rmsf');
    for (let i = at + 2; i < lines.length && /^\d/.test(lines[i]); i++) {
      const f = lines[i].split(' ');
      if (f.length === 11 && f[9] === '.')
        lines[i] = [...f.slice(0, 9), String((Number(f[0]) % 9) + 0.5), f[10]].join(' ');
    }
    const ihm = await load1cbs(p.engine, '8zzh', lines.join('\n'));
    const data = p.models.scene.structureData(ihm.structure)!;
    const range = uncertaintyRange(data);
    expect(range.max).toBeGreaterThan(range.min);
    const loci = StructureElement.Loci.all(data);
    const entries = uncertaintyEntries({ uncertainty: 0.5 }, loci)! as { value: number }[];
    expect(entries.length).toBeGreaterThan(1);
    expect(Math.max(...entries.map((e) => e.value))).toBe(0.5);
    expect(Math.min(...entries.map((e) => e.value))).toBe(0);
    await p.run('representation.wiggle', { mode: 'uncertainty', target: `@${ihm.structure}` });
    expect(p.models.looks.layers(ihm.structure).value).toMatchObject([{ kind: 'wiggle', matches: 'some' }]);
  });

  it('a wiggle layer is a style layer kind: a value from 0 to 1', async () => {
    await expect(
      p.run('representation.add-layer', { target: 'ligand', kind: 'wiggle', value: 2 }),
    ).rejects.toMatchObject({ code: 'struct.layer.bad-value' });
    await p.run('representation.add-layer', { target: 'ligand', kind: 'wiggle', value: 0.5 });
    expect(wiggleLayers()).toMatchObject([{ kind: 'wiggle', value: 0.5 }]);
    await expect(
      p.run('representation.add-layer', { target: 'ligand', kind: 'wiggle', value: { uncertainty: 3 } }),
    ).rejects.toMatchObject({ code: 'struct.layer.bad-value' });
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
    // what is drawn by it, not the periodic table: the ligand's and the waters' elements
    expect(element.legend.items.map((i) => i.label)).toEqual(['C', 'O']);
    // the theme's own legend is over what is drawn too (one source): the structure's elements, never the periodic table
    const info = p.models.themes.catalog.value.find((t) => t.name === 'element-symbol')!;
    expect(info.legend({ structures: [one.structure] })!.items.map((i) => i.label)).toEqual(['C', 'N', 'O', 'S']);
    expect(info.legend({ structures: [one.structure], drawn: element.representations })).toEqual(element.legend);
    // a drawn node with no data yet (not built): what its structure holds, never an empty legend
    expect(info.legend({ structures: [one.structure], drawn: ['not-built'] })!.items.map((i) => i.label)).toEqual([
      'C',
      'N',
      'O',
      'S',
    ]);
    // everything by element: exactly 1CBS's elements, the common ones first
    await p.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    expect(legends()[0].legend.items.map((i) => i.label)).toEqual(['C', 'N', 'O', 'S']);
    await p.run('representation.color-by', { target: 'all', theme: 'uniform' });
    expect(legends()).toEqual([]);
    await p.run('representation.color-by', { target: 'all', theme: 'chain-id' });
    expect(legends().map((l) => l.theme)).toEqual(['chain-id']);
    expect(legends()[0].label).toBe('Chain Id');
    expect(legends()[0].legend.items.map((i) => i.label)).toEqual(['A']);
  });

  it('1TQN: by element C N O S FE, by chain A and B; the polymer alone A; the theme help and the corner alike', async () => {
    await clearScene(p.engine);
    const tqn = await load1cbs(p.engine, '1tqn', hemeCif());
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    const legends = () => p.models.lookMenu.legends.value;
    const labels = (theme: string) =>
      legends()
        .find((l) => l.theme === theme)
        ?.legend.items.map((i) => i.label);
    const info = (theme: string) => p.models.themes.catalog.value.find((t) => t.name === theme)!;
    await p.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    expect(labels('element-symbol')).toEqual(['C', 'N', 'O', 'S', 'FE']);
    expect(
      info('element-symbol')
        .legend({ structures: [tqn.structure] })!
        .items.map((i) => i.label),
    ).toEqual(['C', 'N', 'O', 'S', 'FE']);
    await p.run('representation.color-by', { target: 'all', theme: 'chain-id' });
    expect(labels('chain-id')).toEqual(['A', 'B']);
    // the polymer alone by chain: its chain only, the corner and the theme over its representation alike
    await p.run('representation.color-by', { target: 'all', theme: 'uniform' });
    await p.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
    const chain = legends().find((l) => l.theme === 'chain-id')!;
    expect(chain.legend.items.map((i) => i.label)).toEqual(['A']);
    expect(info('chain-id').legend({ structures: [tqn.structure], drawn: chain.representations })).toEqual(
      chain.legend,
    );
  });

  it("secondary structure's legend in the theme's words, not its keys", async () => {
    await p.run('representation.color-by', { target: 'all', theme: 'secondary-structure' });
    const labels = p.models.lookMenu.legends.value[0].legend.items.map((i) => i.label);
    expect(labels).toEqual(expect.arrayContaining(['Alpha helix', '3-10 helix', 'Beta strand', 'DNA', 'Other']));
    expect(labels.some((l) => /[a-z][A-Z]/.test(l))).toBe(false);
  });

  it("representation.set-legend hides, shows and toggles one representation's legend: the view's, no step", async () => {
    await p.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    const legends = () => p.models.lookMenu.legends.value;
    expect(legends().map((l) => l.theme)).toEqual(['element-symbol']);
    const steps = p.models.history.steps.value.length;
    const r = await p.run<{ show: boolean }>('representation.set-legend', { ref: one.cartoon, show: false });
    expect(r.data).toEqual({ show: false });
    expect(legends()).toEqual([]);
    expect(p.models.lookMenu.hiddenLegends.value.has(one.cartoon)).toBe(true);
    expect((await p.run('representation.set-legend', { ref: one.cartoon, show: false })).changed).toBe(false);
    // toggled (no `show`): shown again
    expect((await p.run<{ show: boolean }>('representation.set-legend', { ref: one.cartoon })).data).toEqual({
      show: true,
    });
    expect(legends().map((l) => l.theme)).toEqual(['element-symbol']);
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(p.command('representation.set-legend')?.effect).toBe('view');
    // a representation's only: a component is refused, and a ref nothing has
    await expect(p.run('representation.set-legend', { ref: one.polymer, show: false })).rejects.toThrow();
    await expect(p.run('representation.set-legend', { ref: 'no-such-node', show: false })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('a hidden legend is kept across a Remove and its undo: the representation comes back with it hidden', async () => {
    await p.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await p.run('representation.set-legend', { ref: one.cartoon, show: false });
    await p.run('representation.remove', { ref: one.cartoon });
    // kept, not pruned: a ref never names another node
    expect(p.models.lookMenu.hiddenLegends.value.has(one.cartoon)).toBe(true);
    await p.run('history.undo');
    expect(p.models.scene.get(one.cartoon)).toBeDefined();
    expect(p.models.lookMenu.legends.value).toEqual([]);
    await p.run('representation.set-legend', { ref: one.cartoon, show: true });
    expect(p.models.lookMenu.legends.value.map((l) => l.theme)).toEqual(['element-symbol']);
  });
});

/** A stand-in canvas: what the overlay adds and takes away. */
function standIn() {
  const shown = new Set<unknown>();
  let seen = 0;
  const canvas: PreviewCanvas & { shown: Set<unknown>; draws: number; drawn(): Promise<void> } = {
    shown,
    draws: 0,
    /** Resolves when a draw not yet taken was asked: each call takes one (a condition, not a count of turns). */
    async drawn() {
      await until(() => canvas.draws > seen);
      seen++;
    },
    add: (r) => void shown.add(r),
    remove: (r) => void shown.delete(r),
    requestDraw() {
      canvas.draws++;
    },
  };
  return canvas;
}

describe('the preview overlay (plugin › Presets › Menu)', () => {
  const preview = () => presetPreviewOf(p.plugin.config)!;
  const reprsOf = (component: string) =>
    p.models.scene
      .children(component)
      .value.map((r) => (p.engine.state.data.cells.get(r.id)?.obj?.data as { repr: any }).repr);
  let canvas: ReturnType<typeof standIn>;
  let ports: ReturnType<typeof preview>['ports'];
  beforeEach(() => {
    canvas = standIn();
    ports = preview().ports;
    // the clock stopped: the budget is the test's to spend (a slow machine's real time over 200 ms skipped the draw)
    preview().ports = { ...ports, canvas: () => canvas, now: () => 0 };
  });
  afterEach(() => {
    commands().browse(undefined);
    preview().ports = ports;
  });
  /** The types the previews build, built once (a type's first build is not on the budget). */
  const warm = async () => {
    preview().show({ preset: 'polymer-and-ligand' });
    await drawn();
    preview().hide();
  };
  // until the overlay asked for a draw (its representations are built off the frame)
  const drawn = () => canvas.drawn();

  it('drawn on the canvas, the replaced hidden; reverted on menu close, on a run, on a second preview, on dispose', async () => {
    const hidden = p.models.scene.children(one.structure, 'components').value[0].id;
    await rest('structure.apply-preset.polymer-and-ligand');
    await drawn();
    expect(canvas.shown.size).toBeGreaterThan(0);
    expect(reprsOf(hidden).every((r) => !r.state.visible)).toBe(true);
    // the menu closes: the browse ends
    commands().browse(undefined);
    expect(canvas.shown.size).toBe(0);
    expect(reprsOf(hidden).every((r) => r.state.visible)).toBe(true);
    // a second preview takes the first away
    await rest('structure.apply-preset.polymer-and-ligand');
    await drawn();
    const first = [...canvas.shown];
    await rest('structure.apply-preset.polymer-cartoon');
    await drawn();
    expect(first.some((r) => canvas.shown.has(r))).toBe(false);
    // a run
    await p.run('structure.apply-preset.polymer-cartoon');
    expect(canvas.shown.size).toBe(0);
    expect(p.models.lookMenu.preview.value).toBeUndefined();
    await p.run('history.undo');
    // dispose
    preview().show({ preset: 'polymer-cartoon' });
    await drawn();
    preview().dispose();
    expect(canvas.shown.size).toBe(0);
  });

  it('a hidden representation is shown again as it was, not forced on', async () => {
    const comp = p.models.scene.children(one.structure, 'components').value[0].id;
    const [r] = reprsOf(comp);
    r.setState({ visible: false });
    preview().show({ preset: 'polymer-cartoon', mode: 'replace' });
    await drawn();
    preview().hide();
    expect(r.state.visible).toBe(false);
    r.setState({ visible: true });
  });

  it('a throwing createOrUpdate disposes what it made; nothing is drawn', async () => {
    const destroyed: unknown[] = [];
    let n = 0;
    preview().ports = {
      ...preview().ports,
      make: async (type, part, params, c) => {
        if (++n === 2) throw new Error('no geometry');
        const r = await ports.make(type, part, params, c);
        const destroy = r.destroy.bind(r);
        r.destroy = () => {
          destroyed.push(r);
          destroy();
        };
        return r;
      },
    };
    preview().show({ preset: 'polymer-and-ligand' });
    await drawn();
    expect(destroyed.length).toBe(1);
    expect(canvas.shown.size).toBe(0);
    preview().hide();
  });

  it('the mode changed while a row rests: the preview is drawn again in it', async () => {
    await p.run('component.add', { target: 'water', label: 'Mine' });
    await rest('structure.apply-preset.polymer-cartoon');
    expect(p.models.lookMenu.preview.value?.mode).toBe('keep-mine');
    const before = p.models.lookMenu.preview.value!.hides.length;
    commands().setShared('preset', 'replace');
    try {
      expect(p.models.lookMenu.preview.value?.mode).toBe('replace');
      expect(p.models.lookMenu.preview.value!.hides.length).toBe(before + 1);
      // the browse's clear still takes the redrawn one away
      commands().browse(undefined);
      expect(p.models.lookMenu.preview.value).toBeUndefined();
    } finally {
      commands().setShared('preset', 'keep-mine');
    }
  });

  it('built as applying builds it: the cartoon’s secondary structure and quality are the applied one’s (1CBS)', async () => {
    const parts: Structure[] = [];
    const made: Representation.Any[] = [];
    preview().ports = {
      ...preview().ports,
      make: async (...a) => {
        parts.push(a[1]);
        const r = await ports.make(...a);
        made.push(r);
        return r;
      },
    };
    preview().show({ preset: 'polymer-cartoon' });
    await drawn();
    // a child of the structure: its root's secondary structure (helices and sheets, never a coil's trace) and quality
    const data = p.models.scene.structureData(one.structure)!;
    expect(parts[0].root).toBe(data);
    expect(SecondaryStructureProvider.get(parts[0]).value).toBeDefined();
    expect(p.models.lookMenu.preview.value?.coarse).toBeUndefined();
    // the same geometry as the cartoon the load applied on the same atoms
    const applied = reprsOf(one.polymer)[0];
    expect(made[0].props.quality).toBe('auto');
    expect(drawCount(made[0])).toBe(drawCount(applied));
    preview().hide();
  });

  it('a build that fails part way releases what it attached; the type’s `getData` is what it draws (as the transform)', async () => {
    const provider = p.engine.representation.structure.registry.get('cartoon') as any;
    const detach = vi.spyOn(provider.ensureCustomProperties, 'detach');
    const release = vi.spyOn(Theme, 'releaseDependencies');
    const factory = provider.factory;
    provider.factory = () => {
      throw new Error('no factory');
    };
    try {
      const data = p.models.scene.structureData(one.structure)!;
      const part = partOf(Structure.toStructureElementLoci(data), data);
      const params = createStructureRepresentationParams(p.engine, part, { type: 'cartoon' });
      await expect(ports.make('cartoon', part, params, canvas)).rejects.toThrow('no factory');
      expect(detach).toHaveBeenCalledTimes(1);
      expect(release).toHaveBeenCalledTimes(1);
    } finally {
      provider.factory = factory;
      detach.mockRestore();
      release.mockRestore();
    }
    // getData: its result is the data built (and attached to)
    const seen: Structure[] = [];
    provider.getData = (s: Structure) => {
      seen.push(s);
      return s;
    };
    try {
      preview().show({ preset: 'polymer-cartoon' });
      await drawn();
      expect(seen.length).toBeGreaterThan(0);
      expect(seen[0].root).toBe(p.models.scene.structureData(one.structure));
    } finally {
      delete provider.getData;
      preview().hide();
    }
  });

  it('a type’s first build is not on the budget: a small structure’s preview is never coarse for coming first', async () => {
    const fresh = await sceneTestPlugin({
      features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look, LookMenu],
      config: { presets: { preview: true } },
    });
    try {
      await load1cbs(fresh.engine);
      const pv = presetPreviewOf(fresh.plugin.config)!;
      const own = pv.ports;
      const c = standIn();
      let t = 0;
      const budget = fresh.plugin.config.presets.previewBudgetMs;
      const built = new Set<string>();
      pv.ports = {
        ...own,
        canvas: () => c,
        now: () => t,
        make: async (...a) => {
          // a type's first build compiles and warms: over the budget once
          if (!built.has(a[0])) t += budget * 2;
          built.add(a[0]);
          return own.make(...a);
        },
      };
      pv.show({ preset: 'polymer-and-ligand' });
      await until(() => c.draws > 0);
      expect(c.shown.size).toBeGreaterThan(0);
      expect(pv.shown.value).toMatchObject({ preset: 'polymer-and-ligand' });
      expect(pv.shown.value?.coarse).toBeUndefined();
      expect(pv.shown.value?.skipped).toBeUndefined();
      pv.hide();
    } finally {
      await fresh.dispose();
    }
  });

  it('under the size gate over its budget: skipped with the reason, never drawn coarse', async () => {
    let t = 0;
    const budget = p.plugin.config.presets.previewBudgetMs;
    const qualities: unknown[] = [];
    await warm();
    preview().ports = {
      ...preview().ports,
      now: () => t,
      make: async (...a) => {
        qualities.push((a[2] as { type: { params: { quality?: string } } }).type.params.quality);
        t += budget + 1;
        return ports.make(...a);
      },
    };
    preview().show({ preset: 'polymer-cartoon' });
    await until(() => !!p.models.lookMenu.preview.value?.skipped);
    expect(canvas.shown.size).toBe(0);
    expect(qualities).toEqual(['auto']);
    expect(p.models.lookMenu.preview.value?.coarse).toBeUndefined();
    expect(p.models.lookMenu.preview.value?.skipped).toBe(`No preview: over ${budget} ms`);
    preview().hide();
  });

  it('the preview port shows a { show } value until the next one or the clear', () => {
    const port = previewPort();
    const off: string[] = [];
    port.set({ show: () => () => off.push('a') });
    port.set({ show: () => () => off.push('b') });
    expect(off).toEqual(['a']);
    port.clear();
    expect(off).toEqual(['a', 'b']);
  });
});

describe('past the size gate (config.presets.previewCoarseAtoms): coarse keeps the type’s look', () => {
  let big: SceneTestPlugin;
  let c: ReturnType<typeof standIn>;
  let own: PresetPreviewModel['ports'];
  const pv = () => presetPreviewOf(big.plugin.config)!;
  beforeAll(async () => {
    big = await sceneTestPlugin({
      features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look, LookMenu],
      config: { presets: { preview: true, previewCoarseAtoms: 100 } },
    });
    await load1cbs(big.engine);
    own = pv().ports;
    c = standIn();
    // the types built once (their first build is not on the budget)
    pv().ports = { ...own, canvas: () => c, now: () => 0 };
    pv().show({ preset: 'polymer-and-ligand' });
    await until(() => c.draws > 0);
    pv().hide();
  });
  afterAll(() => big.dispose());

  it('over its budget at the applied quality: drawn once more coarse (low, not a trace); the row says so', async () => {
    let t = 0;
    const budget = big.plugin.config.presets.previewBudgetMs;
    const qualities: unknown[] = [];
    pv().ports = {
      ...own,
      canvas: () => c,
      now: () => t,
      make: async (...a) => {
        const quality = (a[2] as { type: { params: { quality?: string } } }).type.params.quality;
        qualities.push(quality);
        // the applied quality is slow, the coarse one fits
        if (quality === 'auto') t += budget + 1;
        return own.make(...a);
      },
    };
    pv().show({ preset: 'polymer-cartoon' });
    // the applied drawing taken away, then the coarse one drawn
    await until(() => qualities.length === 2 && c.shown.size > 0);
    // 1CBS applies `higher` (auto, by its size): coarse is `low`, a cartoon still (never the lowest's flat trace)
    expect(qualities).toEqual(['auto', 'low']);
    expect(c.shown.size).toBeGreaterThan(0);
    expect(pv().shown.value).toMatchObject({ coarse: true });
    expect(pv().shown.value?.skipped).toBeUndefined();
    pv().hide();
    // the row says so, and the next rest draws coarse at once
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      big.plugin.commands.children('preset');
      big.plugin.commands.browse('structure.apply-preset.polymer-cartoon');
      await vi.advanceTimersByTimeAsync(200);
    } finally {
      vi.useRealTimers();
    }
    expect(big.plugin.commands.browsing.value?.count).toMatch(/· coarse preview$/);
    expect(pv().shown.value?.coarse).toBe(true);
    big.plugin.commands.browse(undefined);
  });

  it('over its budget (the dry run and the draw, the clock port) even coarse: skipped with the reason, never drawn late', async () => {
    let t = 0;
    const budget = big.plugin.config.presets.previewBudgetMs;
    pv().ports = {
      ...own,
      canvas: () => c,
      now: () => t,
      make: async (...a) => {
        t += budget;
        return own.make(...a);
      },
    };
    pv().show({ preset: 'polymer-and-ligand' });
    await until(() => !!pv().shown.value?.skipped);
    expect(c.shown.size).toBe(0);
    const reason = pv().shown.value?.skipped;
    expect(reason).toBe(`No preview: over ${budget} ms, even coarse`);
    expect(pv().slow('polymer-and-ligand', pv().shown.value!.structures[0])).toBe(reason);
    pv().hide();
  });

  it('the coarse quality: a few steps down, none where the applied one is low already', () => {
    const data = big.models.scene.structureData(big.models.scene.roots.value[0].id)!;
    expect(appliedQuality(data, undefined)).toBe('higher');
    expect(coarseQuality(data, undefined)).toBe('low');
    expect(coarseQuality(data, { quality: 'low' })).toBe('lower');
    expect(coarseQuality(data, { quality: 'lowest' })).toBeUndefined();
  });
});

describe('count under config.preview.maxAtoms', () => {
  it('a structure past the bound is not built per hover: the count and the preview say why', async () => {
    const small = await sceneTestPlugin({
      features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look, LookMenu],
      config: { presets: { preview: true }, preview: { maxAtoms: 100 } },
    });
    try {
      await load1cbs(small.engine);
      const resolve = vi.spyOn(small.models.presets, 'resolve');
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      try {
        small.plugin.commands.children('preset');
        small.plugin.commands.browse('structure.apply-preset.polymer-cartoon');
        await vi.advanceTimersByTimeAsync(200);
      } finally {
        vi.useRealTimers();
      }
      const why = /^No preview: [\d,]+ atoms, over the 100 bound$/;
      expect(small.plugin.commands.browsing.value?.count).toMatch(why);
      expect(small.models.lookMenu.preview.value?.skipped).toMatch(why);
      expect(resolve).not.toHaveBeenCalled();
      small.plugin.commands.browse(undefined);
    } finally {
      await small.dispose();
    }
  });
});

/** A representation's geometry: the elements its objects draw. */
function drawCount(repr: Representation.Any): number {
  let n = 0;
  for (const o of repr.renderObjects) n += (o.values as { drawCount: { ref: { value: number } } }).drawCount.ref.value;
  return n;
}
