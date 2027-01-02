/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { StateTransformer } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { Volume } from '@molstar/model/model/volume';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ExternalStructureColorThemeProvider } from '@molstar/engine/themes/external-structure';
import { ExternalVolumeColorThemeProvider } from '@molstar/engine/themes/external-volume';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;

/** A volume of one value around the origin. */
const OneValue = StateTransformer.create<SO.Root, SO.Volume.Data, { value: number }>('external-themes-test', {
  name: 'one-value',
  from: [SO.Root],
  to: [SO.Volume.Data],
  display: { name: 'One Value' },
  params: () => ({ value: PD.Numeric(0) }) as any,
  apply: ({ params: { value } }) => {
    const space = Tensor.Space([4, 4, 4], [2, 1, 0], Float32Array);
    const data = space.create();
    data.fill(value);
    const matrix = Mat4.fromScaling(Mat4(), Vec3.create(10, 10, 10));
    Mat4.setTranslation(matrix, Vec3.create(-15, -15, -15));
    const stats = { min: value, max: value, mean: value, sigma: 0 };
    const grid = { ...Volume.One.grid, transform: { kind: 'matrix' as const, matrix }, stats };
    return new SO.Volume.Data({ ...Volume.One, grid: { ...grid, cells: Tensor.create(space, data) } });
  },
});

// what a color theme names, by the colors drawn: evaluated is not painted (state/_spec/dependencies.md §2)
describe.skipIf(!WebGPU.module)('a theme colored by what it names', () => {
  let plugin: HeadlessPluginContext;

  beforeEach(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
    const { colorThemeRegistry } = plugin.representation.structure.themes;
    for (const p of [ExternalVolumeColorThemeProvider, ExternalStructureColorThemeProvider])
      if (!colorThemeRegistry.has(p as never)) colorThemeRegistry.add(p as never);
    plugin.state.data.registerRefResolver(
      'test',
      () => undefined,
      (tree) =>
        [...tree.transforms.values()].flatMap((t) => (t.tags?.includes('is-named') ? [['named', t.ref] as const] : [])),
    );
  });
  afterEach(() => plugin?.dispose());

  /** A structure of an atom a chain, at `x`. */
  async function structureOf(...xs: number[]) {
    const pdb = xs.map(
      (x, i) =>
        `ATOM  ${i + 1}`.padEnd(12) +
        ` CA  ALA ${'AB'[i]}   1    ${x.toFixed(3).padStart(8)}   0.000   0.000  1.00  0.00           C`,
    );
    const data = await plugin.builders.data.rawData({ data: `${pdb.join('\n')}\nEND\n`, label: 'atoms' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    return plugin.builders.structure.createStructure(await plugin.builders.structure.createModel(trajectory));
  }

  async function draw(color: string, colorParams: object) {
    await plugin.builders.structure.representation.addRepresentation(await structureOf(0), {
      type: 'gaussian-surface',
      typeParams: { tryUseGpu: false },
      color,
      colorParams: { ...colorParams, defaultColor: Color(0x00ff00) },
    } as never);
    const canvas = plugin.canvas3d!;
    canvas.commit(true);
    canvas.camera.setState(
      { position: Vec3.create(0, 0, 20), target: Vec3.create(0, 0, 0), up: Vec3.create(0, 1, 0), fov: 0.2 },
      0,
    );
  }

  /** What is drawn at the middle: which of red, green and blue is most, and the color itself. */
  async function middle() {
    plugin.canvas3d!.commit(true);
    const { data } = await plugin.getImageRaw({ width: Size, height: Size });
    const o = ((Size / 2) * Size + Size / 2) * 4;
    const rgb = [data[o], data[o + 1], data[o + 2]];
    const most = Math.max(...rgb);
    if (most - Math.min(...rgb) < 60) return `none: ${rgb}`;
    return ['red', 'green', 'blue'][rgb.indexOf(most)];
  }

  const named = (ref: string) => {
    const b = plugin.build();
    const { tree } = plugin.state.data;
    for (const t of tree.transforms.values())
      if (t.tags?.includes('is-named'))
        b.currentTree.setTags(
          t.ref,
          t.tags.filter((tag) => tag !== 'is-named'),
        );
    if (ref) b.currentTree.setTags(ref, [...(tree.transforms.get(ref).tags ?? []), 'is-named']);
    return b.commit();
  };

  it('a volume: a name taken, moved to another, gone', async () => {
    const domain = { name: 'custom', params: [0, 1] };
    const list = { kind: 'interpolate', colors: [Color(0xff0000), Color(0x0000ff)] };
    const coloring = { name: 'absolute-value', params: { domain, list } };
    await draw('external-volume', { volume: { ref: 'named' }, coloring });
    expect(await middle()).toBe('green');
    const make = (ref: string, value: number) => plugin.build().toRoot().apply(OneValue, { value }, { ref }).commit();
    await make('zero', 0);
    await make('one', 1);
    await named('zero');
    expect(await middle()).toBe('red');
    await named('one');
    expect(await middle()).toBe('blue');
    await plugin.build().to('one').update({ value: 0 }).commit();
    expect(await middle()).toBe('red');
    await plugin.build().delete('one').commit();
    expect(await middle()).toBe('green');
  });

  it('a structure: a name taken, moved to another, gone', { tags: ['medium'] }, async () => {
    const colorList = { kind: 'set', colors: [Color(0xff0000), Color(0x0000ff)] };
    const palette = { name: 'colors', params: { list: colorList } };
    const style = { name: 'chain-id', params: { palette } };
    await draw('external-structure', { structure: { ref: 'named' }, style });
    expect(await middle()).toBe('green');
    // (the atom drawn is nearest to chain A of both; the chains of each further structure go on in the palette: the
    // second color, then the first again)
    const a = await structureOf(0);
    const b = await structureOf(0, 100);
    await named(a.ref);
    const one = await middle();
    await named(b.ref);
    const other = await middle();
    expect([one, other]).toEqual(['blue', 'red']);
    await plugin.build().delete(b.ref).commit();
    expect(await middle()).toBe('green');
  });
});
