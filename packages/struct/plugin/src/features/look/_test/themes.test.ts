/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { paletteColors } from '../themes.js';

// Themes as providers on 1CBS (plugin › Themes): what applies, color by, the palette, previews, annotations, the look.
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

type Theme = { name: string; params: Record<string, unknown> };
const colorTheme = (ref: string) =>
  (p.engine.state.data.cells.get(ref)!.transform.params as { colorTheme: Theme }).colorTheme;
const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));

describe('themes as providers (F-REPR-9)', () => {
  it("lists the engine's color themes; applies answers per structure, and a form's choices follow it", () => {
    const names = p.models.themes.catalog.value.map((t) => t.name);
    expect(names).toEqual(expect.arrayContaining(['chain-id', 'element-symbol', 'sequence-id', 'uncertainty']));
    const target = { structures: [one.structure] };
    expect(p.models.themes.applies(target, 'chain-id').value).toBe('all');
    expect(p.models.themes.applies(target, 'no-such-theme').value).toBe('none');
    const choices = p.models.themes.choices(target);
    expect(choices.every((c) => c.applies === 'all')).toBe(true);
    expect(choices.map((c) => c.name)).toContain('chain-id');
    const chain = p.models.themes.catalog.value.find((t) => t.name === 'chain-id')!;
    expect(chain.params(target)).toHaveProperty('palette');
    expect(chain.legend(target)?.kind).toBe('categorical');
  });

  it('a part’s color stays over a theme, which the answer says', async () => {
    await p.run('representation.color', { target: 'ligand', color: 'red' });
    const under = 'lies over it: Clear the parts’ styles takes it off';
    const by = async (target: string, theme: string) =>
      (await p.run('representation.color-by', { target, theme })).message;
    expect(await by('polymer', 'chain-id')).not.toContain('lies over');
    await p.run('representation.color', { target: 'polymer', color: 'red' });
    expect(await by('polymer', 'sequence-id')).toContain(under);
    expect(await by('polymer', 'sequence-id')).toContain(under);
    await p.run('representation.clear-layers', { structure: one.structure });
    expect(await by('polymer', 'chain-id')).not.toContain('lies over');
  });

  it('colorsOver counts the parts’ colors that show over a target; one cleared there no more', async () => {
    const { looks } = p.models;
    await p.run('representation.clear-layers', { structure: one.structure });
    expect(looks.colorsOver('polymer')).toBe(0);
    await p.run('representation.color', { target: 'ligand', color: 'red' });
    expect(looks.colorsOver('polymer')).toBe(0);
    // reaching past the polymer: only its part of it is taken off
    await p.run('representation.color', { target: 'all', color: 'blue' });
    expect(looks.colorsOver('polymer')).toBe(1);
    await p.run('representation.clear-layers', { target: `@${one.cartoon}`, kind: 'color' });
    expect(looks.colorsOver(`@${one.cartoon}`)).toBe(0);
    // Color by's own answer too: nothing lies over what was cleared
    const by = await p.run('representation.color-by', { target: `@${one.cartoon}`, theme: 'element-symbol' });
    expect(by.changed).toBe(true);
    expect(by.message).not.toContain('over it');
    await p.run('history.undo');
    expect(looks.committedLayers(one.structure).value.length).toBeGreaterThan(1);
    await p.run('representation.clear-layers', { structure: one.structure });
  });

  it('color by a theme is one undo step; an unknown theme or nothing shown is refused', async () => {
    const before = tree();
    const r = await p.run('representation.color-by', { target: 'polymer', theme: 'sequence-id' });
    expect(r.changed).toBe(true);
    expect(colorTheme(one.cartoon).name).toBe('sequence-id');
    expect((await p.run('representation.color-by', { target: 'polymer', theme: 'sequence-id' })).changed).toBe(false);
    await p.run('history.undo');
    expect(tree()).toBe(before);
    await expect(p.run('representation.color-by', { target: 'polymer', theme: 'nope' })).rejects.toMatchObject({
      code: 'struct.theme.unknown',
    });
    await expect(p.run('representation.color-by', { target: 'water', theme: 'chain-id' })).rejects.toMatchObject({
      code: 'struct.theme.no-representation',
    });
  });

  it('a theme whose property fetch rejects fails the command with the error; the previous coloring stays', async () => {
    const start = tree();
    await p.run('representation.color-by', { target: 'polymer', theme: 'element-symbol' });
    const colored = tree();
    const steps = () => p.models.history.steps.value.length;
    const provider = (await p.models.themes.ensure('sequence-id'))! as {
      label: string;
      ensureCustomProperties?: unknown;
    };
    provider.ensureCustomProperties = {
      attach: async () => Promise.reject(new Error('503 Service Unavailable')),
      detach() {},
    };
    const stepsBefore = steps();
    // read before the lane: it failed there, so the engine's tree is never touched
    let updates = 0;
    const sub = p.engine.state.data.events.changed.subscribe((e) => {
      if (e.inTransaction) updates++;
    });
    try {
      await expect(p.run('representation.color-by', { target: 'polymer', theme: 'sequence-id' })).rejects.toMatchObject(
        {
          code: 'struct.properties.failed',
          message: expect.stringMatching(/^"[^"]+" failed: .*503 Service Unavailable/),
        },
      );
      expect(updates).toBe(0);
      expect(colorTheme(one.cartoon).name).toBe('element-symbol');
      expect(tree()).toBe(colored);
      expect(steps()).toBe(stepsBefore);
      expect([...p.engine.state.data.cells.values()].every((c) => c.status === 'ok')).toBe(true);
    } finally {
      sub.unsubscribe();
      delete provider.ensureCustomProperties;
    }
    // Undo returns to the earlier coloring's before: the failed run left nothing to undo
    await p.run('history.undo');
    expect(tree()).toBe(start);
    // the theme's fetch fixed: the same command applies it
    expect((await p.run('representation.color-by', { target: 'polymer', theme: 'sequence-id' })).changed).toBe(true);
  });

  it('a theme that applies to none of the structures fails on its field (EC-310)', async () => {
    // a uniform color for nothing: the uncertainty theme needs B-factors 1CBS has, so use a model without: none here;
    // the registry's isApplicable is asked per structure, so a theme refusing every one is `not-applicable`
    // a lazy theme: loaded and registered on first use
    const provider = (await p.models.themes.ensure('uncertainty'))!;
    const isApplicable = provider.isApplicable;
    (provider as { isApplicable: typeof isApplicable }).isApplicable = () => false;
    try {
      await expect(p.run('representation.color-by', { target: 'polymer', theme: 'uncertainty' })).rejects.toMatchObject(
        {
          code: 'struct.theme.not-applicable',
          data: { field: 'theme' },
        },
      );
      expect(p.models.themes.choices({ structures: [one.structure] }).map((c) => c.name)).not.toContain('uncertainty');
    } finally {
      (provider as { isApplicable: typeof isApplicable }).isApplicable = isApplicable;
    }
  });

  it('the palette is committed: every categorical theme re-colored in one step, undone with it', async () => {
    expect(p.models.looks.palette.value).toBe('default');
    await p.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
    const steps = p.models.history.steps.value.length;
    await p.run('representation.set-palette', { palette: 'colorblind' });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const palette = colorTheme(one.cartoon).params.palette as { name: string; params: { list: { colors: number[] } } };
    expect(palette.name).toBe('colors');
    expect(palette.params.list.colors).toEqual(paletteColors('colorblind'));
    expect((await p.run('representation.set-palette', { palette: 'colorblind' })).changed).toBe(false);
    await p.run('history.undo');
    expect(p.models.looks.palette.value).toBe('default');
    await expect(p.run('representation.set-palette', { palette: 'nope' })).rejects.toMatchObject({
      code: 'struct.theme.bad-palette',
    });
    // `standard`: each theme's own palette (sessions without one keep their colors)
    await p.run('representation.set-palette', { palette: 'standard' });
    const own = p.models.themes.provider('chain-id')!.defaultValues as { palette: unknown };
    expect(colorTheme(one.cartoon).params.palette).toEqual(own.palette);
  });

  it('previews are computed headless, cached by version, params and palette; a theme that needs data waits', async () => {
    const a = await p.models.themes.preview(one.structure, { kind: 'color', name: 'sequence-id' });
    expect(a.state).toBe('ready');
    expect(a.colors.length).toBeGreaterThan(100);
    expect(a.colors.length).toBeLessThanOrEqual(512);
    const computed = p.models.themes.computed;
    const b = await p.models.themes.preview(one.structure, { kind: 'color', name: 'sequence-id' });
    expect(b).toBe(a);
    expect(p.models.themes.computed).toBe(computed);
    const ss = await p.models.themes.preview(one.structure, { kind: 'color', name: 'secondary-structure' });
    expect(ss).toMatchObject({ state: 'placeholder', needs: 'Secondary Structure' });
    await expect(p.models.themes.preview(one.structure, { kind: 'color', name: 'nope' })).rejects.toMatchObject({
      code: 'struct.theme.unknown',
    });
  });

  it('annotations list what the structure carries and apply it as color (F-ANNOT-1)', async () => {
    const list = await p.run<{ id: string }[]>('annotation.list', { structure: one.structure });
    expect(list.data!.map((a) => a.id)).toEqual(expect.arrayContaining(['uncertainty', 'secondary-structure']));
    await p.run('annotation.apply', { structure: one.structure, id: 'uncertainty' });
    expect(colorTheme(one.cartoon).name).toBe('uncertainty');
    await expect(p.run('annotation.apply', { structure: one.structure, id: 'chain-id' })).rejects.toMatchObject({
      code: 'struct.theme.not-applicable',
    });
  });
});

describe("the look's defaults (F-LOOK-1, F-LOOK-2)", () => {
  it('follow-look: its own values go, one undo step; again, unchanged', async () => {
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.ignoreLight', value: true });
    const steps = p.models.history.steps.value.length;
    expect((await p.run('representation.follow-look', { ref: one.cartoon })).changed).not.toBe(false);
    expect(p.models.looks.overrides(one.cartoon)).toEqual([]);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect((await p.run('representation.follow-look', { ref: one.cartoon })).changed).toBe(false);
    await p.run('history.undo');
    expect(p.models.looks.overrides(one.cartoon)).toEqual(['ignoreLight']);
    await p.run('representation.follow-look', { ref: one.cartoon });
  });

  it('a changed default reaches the representations on the old one; an override is kept; one undo step', async () => {
    const before = tree();
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.ignoreLight', value: true });
    expect(p.models.looks.overrides(one.cartoon)).toEqual(['ignoreLight']);
    await p.run('representation.set', { target: 'ligand', type: 'ball-and-stick' });
    const ligand = p.models.scene.children(one.structure, 'components').value.find((c) => c.label === 'Ligand')!;
    const bs = p.models.scene.children(ligand.id).value[0].id;
    const steps = p.models.history.steps.value.length;
    await p.run('look.set', { values: { quality: 'high', ignoreLight: false } });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const typeParams = (ref: string) =>
      (p.engine.state.data.cells.get(ref)!.transform.params as { type: { params: Record<string, unknown> } }).type
        .params;
    expect(typeParams(bs).quality).toBe('high');
    expect(typeParams(one.cartoon).quality).toBe('high');
    // the cartoon's own ignore light (an override) is kept
    expect(typeParams(one.cartoon).ignoreLight).toBe(true);
    const got = await p.run<{ quality: string }>('look.get');
    expect(got.data!.quality).toBe('high');
    await p.run('history.undo');
    expect((await p.run<{ quality: string }>('look.get')).data!.quality).toBe('auto');
    await p.run('look.set', { values: { quality: 'low' } });
    await p.run('look.reset');
    expect((await p.run<{ quality: string }>('look.get')).data!.quality).toBe('auto');
    for (let i = 0; i < 4; i++) await p.run('history.undo');
    expect(tree()).toBe(before);
    await expect(p.run('look.set', { values: { quality: 'ultra' } })).rejects.toMatchObject({
      code: 'struct.look.bad-value',
    });
  });
});
