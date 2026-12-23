/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { SecondaryStructureColorThemeProvider } from '@molstar/graphics/theme/color/secondary-structure';
import { setPath } from '../index.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
// each test from one fresh load: the tests run shuffled too
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

type Params = { type: { name: string; params: Record<string, unknown> }; colorTheme: { name: string } };
const params = (ref: string) => p.engine.state.data.cells.get(ref)!.transform.params as Params;
const reprsOf = (component: string) =>
  p.models.scene.children(component).value.filter((n) => n.kind === 'representation');

describe('representation.set: show a target as a type (F-REPR-1)', () => {
  it('a search for a type finds it: "Show as Spacefill", its sentence with the type set; greyed with nothing loaded', async () => {
    const { commands } = p.plugin;
    const first = (text: string) => {
      const m = commands.query(text).matches[0]!;
      return `${m.command.title} ${m.preset?.title}`;
    };
    expect(first('spacefill')).toBe('Show as Spacefill');
    expect(first('cpk')).toBe('Show as Spacefill');
    // one loaded on first use is there before
    expect(first('gaussian volume')).toBe('Show as Gaussian Volume');
    const hit = commands.query('spacefill').matches[0]!;
    // the same object at each reading: its row is kept as one types
    expect(commands.query('spacefill').matches[0]!.preset).toBe(hit.preset);
    const r = commands.open('representation.set', { preset: hit.preset!.id });
    if (r.kind !== 'form') throw new Error('expected a form');
    expect(r.invocation.values()).toMatchObject({ type: 'spacefill' });
    commands.close();
    clearScene(p.engine);
    await p.plugin.settle();
    expect(commands.query('spacefill').matches[0]!.blocked).toBe('Nothing is loaded.');
  });

  it("shows a keyword's component as a type, making the component; again changes nothing (EC-9)", async () => {
    const r = await p.run('representation.set', { target: 'ligand', type: 'ball-and-stick' });
    expect(r.changed).toBe(true);
    const ligand = p.models.scene.children(one.structure, 'components').value.find((c) => c.label === 'Ligand')!;
    expect(reprsOf(ligand.id).map((n) => params(n.id).type.name)).toEqual(['ball-and-stick']);
    expect((await p.run('representation.set', { target: 'ligand', type: 'ball-and-stick' })).changed).toBe(false);
  });

  it('a surface type loads on first use: `set` and `update` register it, no preset needed (viewer › Scene › Inspector)', async () => {
    const r = await p.run('representation.set', { target: `@${one.polymer}`, type: 'gaussian-surface' });
    expect(r.changed, r.message).toBe(true);
    expect(reprsOf(one.polymer).map((n) => params(n.id).type.name)).toContain('gaussian-surface');
    const cartoon = reprsOf(one.polymer).find((n) => params(n.id).type.name === 'cartoon')!;
    const u = await p.run('representation.update', { ref: cartoon.id, path: 'type.name', value: 'molecular-surface' });
    expect(u.changed, u.message).toBe(true);
    expect(params(cartoon.id).type.name).toBe('molecular-surface');
  });

  it('`replace`: the component shows only the type (the others removed, one step)', async () => {
    await p.run('representation.set', { target: `@${one.polymer}`, type: 'spacefill' });
    expect(reprsOf(one.polymer)).toHaveLength(2);
    await p.run('representation.set', { target: `@${one.polymer}`, type: 'ball-and-stick', replace: true });
    expect(reprsOf(one.polymer).map((n) => params(n.id).type.name)).toEqual(['ball-and-stick']);
  });

  it('`label` names the component it makes (v5’s component with a representation): one step', async () => {
    const steps = p.models.history.steps.value.length;
    await p.run('representation.set', { target: 'A:1-5', type: 'spacefill', label: 'N-terminus' });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const made = p.models.scene.children(one.structure, 'components').value.find((c) => c.label === 'N-terminus')!;
    expect(reprsOf(made.id).map((n) => params(n.id).type.name)).toEqual(['spacefill']);
  });

  it('on a component node adds the type beside its others; given params, updates that type', async () => {
    await p.run('representation.set', { target: `@${one.polymer}`, type: 'spacefill' });
    expect(reprsOf(one.polymer).map((n) => params(n.id).type.name)).toEqual(['cartoon', 'spacefill']);
    const r = await p.run('representation.set', {
      target: `@${one.polymer}`,
      type: 'spacefill',
      params: { alpha: 0.5 },
    });
    expect(r.changed).toBe(true);
    const spacefill = reprsOf(one.polymer).find((n) => params(n.id).type.name === 'spacefill')!;
    expect(params(spacefill.id).type.params.alpha).toBe(0.5);
  });

  it('an unknown type is refused', async () => {
    await expect(p.run('representation.set', { target: 'ligand', type: 'nope' })).rejects.toMatchObject({
      code: 'struct.representation.unknown-type',
    });
  });
});

describe('representation.update, set-visibility, remove (F-REPR-2)', () => {
  it('sets one param by its path; the same value again changes nothing', async () => {
    const r = await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.3 });
    expect(r.changed).toBe(true);
    expect(params(one.cartoon).type.params.alpha).toBe(0.3);
    expect(
      (await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.3 })).changed,
    ).toBe(false);
    await expect(
      p.run('representation.update', { ref: one.cartoon, path: 'type.nope.x', value: 1 }),
    ).rejects.toMatchObject({
      code: 'struct.representation.no-path',
    });
  });

  it("a new type takes its own size theme where the old type's default stood; one chosen on purpose stays", async () => {
    const size = (ref: string) =>
      (p.engine.state.data.cells.get(ref)!.transform.params as { sizeTheme: { name: string; params: object } })
        .sizeTheme;
    expect(size(one.cartoon).name).toBe('uniform');
    // the strip's write (a whole `type`) and the form's (`type.name`): spacefill, then back, as Show as draws them
    await p.run('representation.update', { ref: one.cartoon, path: 'type', value: { name: 'spacefill', params: {} } });
    expect(size(one.cartoon).name).toBe('physical');
    await p.run('representation.update', { ref: one.cartoon, path: 'type.name', value: 'cartoon' });
    expect(size(one.cartoon).name).toBe('uniform');
    // a uniform size of its own (its value changed): kept through a switch
    await p.run('representation.update', { ref: one.cartoon, path: 'sizeTheme.params.value', value: 2 });
    await p.run('representation.update', { ref: one.cartoon, path: 'type.name', value: 'spacefill' });
    expect(size(one.cartoon)).toMatchObject({ name: 'uniform', params: { value: 2 } });
    // another param of the type: the size theme untouched
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 });
    expect(size(one.cartoon).name).toBe('uniform');
  });

  it('refuses a path through a prototype, a choice the mapped param has not, a value its param refuses', async () => {
    const before = JSON.stringify(params(one.cartoon));
    for (const path of ['constructor', 'type.params.constructor', '__proto__.x', 'type.toString'])
      await expect(p.run('representation.update', { ref: one.cartoon, path, value: 1 })).rejects.toMatchObject({
        code: 'struct.representation.no-path',
      });
    for (const [path, value] of [
      ['colorTheme.name', 'no-such-theme'],
      ['type.params.alpha', 'half'],
      ['type.params.alpha', 7],
      ['type.params.quality', 'ultra'],
      ['colorTheme', 'chain-id'],
    ] as const)
      await expect(p.run('representation.update', { ref: one.cartoon, path, value })).rejects.toMatchObject({
        code: 'struct.representation.bad-value',
      });
    expect(JSON.stringify(params(one.cartoon))).toBe(before);
  });

  it('checks against the definition the update applies with: a theme registered after the cell was made is a choice', async () => {
    // a theme loaded on demand (a script's `color ss`): the cell's kept definition dates from before it
    const registry = p.engine.representation.structure.themes.colorThemeRegistry;
    registry.add(SecondaryStructureColorThemeProvider);
    try {
      expect(
        (
          await p.run('representation.update', {
            ref: one.cartoon,
            path: 'colorTheme.name',
            value: 'secondary-structure',
          })
        ).changed,
      ).toBe(true);
      expect(params(one.cartoon).colorTheme.name).toBe('secondary-structure');
      // a whole value too, as a script sets it
      expect(
        (
          await p.run('representation.update', {
            ref: one.cartoon,
            path: 'colorTheme',
            value: { name: 'element-symbol', params: {} },
          })
        ).changed,
      ).toBe(true);
      // still no name the engine does not know
      await expect(
        p.run('representation.update', { ref: one.cartoon, path: 'colorTheme.name', value: 'no-such-theme' }),
      ).rejects.toMatchObject({ code: 'struct.representation.bad-value' });
    } finally {
      await p.run('representation.update', { ref: one.cartoon, path: 'colorTheme.name', value: 'chain-id' });
      registry.remove(SecondaryStructureColorThemeProvider);
    }
  });

  it("a mapped param's name starts its params from the new choice's defaults", async () => {
    // the minimal engine registers the themes its representations bring: element symbol and chain id
    await p.run('representation.update', { ref: one.cartoon, path: 'colorTheme.name', value: 'element-symbol' });
    const theme = params(one.cartoon).colorTheme as { name: string; params: Record<string, unknown> };
    expect(theme.name).toBe('element-symbol');
    expect(theme.params).toHaveProperty('carbonColor');
  });

  it('setPath leaves the rest as it was', () => {
    const before = { a: { b: 1, c: 2 }, d: 3 };
    expect(setPath(before, undefined, 'a.b', 5)).toEqual({ a: { b: 5, c: 2 }, d: 3 });
    expect(before.a.b).toBe(1);
  });

  it('hides, shows, removes', async () => {
    expect((await p.run('representation.set-visibility', { ref: one.cartoon, visible: false })).changed).toBe(true);
    expect((await p.run('representation.set-visibility', { ref: one.cartoon, visible: false })).changed).toBe(false);
    expect(p.models.scene.get(one.cartoon)?.visible).toBe(false);
    await p.run('representation.remove', { ref: one.cartoon });
    expect(p.models.scene.get(one.cartoon)).toBeUndefined();
    await expect(p.run('representation.remove', { ref: one.polymer })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });
});

describe("representation.update's message (plugin › Commands › Results)", () => {
  it("a sentence in the person's terms, never a param path", async () => {
    const polymer = p.models.scene.get(one.polymer)!.label;
    const type = await p.run('representation.update', { ref: one.cartoon, path: 'type.name', value: 'ball-and-stick' });
    expect(type.message).toBe(`${polymer} shown as Ball & Stick`);
    const theme = await p.run('representation.update', { ref: one.cartoon, path: 'colorTheme.name', value: 'uniform' });
    expect(theme.message).toBe(`${polymer} colored by Uniform`);
    const alpha = await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 });
    expect(alpha.message).toMatch(new RegExp(`^${polymer}: \\S.* changed$`));
    for (const m of [type.message, theme.message, alpha.message]) expect(m).not.toMatch(/'|\.name|params\./);
  });
});
