/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { type Model, Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model as ModelNs } from '@molstar/model/model/structure/model';
import { SegmentedArray } from '@molstar/graphics/gl/segmented-array';
import { SpacefillRepresentationProvider } from '@molstar/graphics/repr/structure/representation/spacefill';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Theme } from '@molstar/graphics/theme/theme';
import { UncertaintyColorThemeProvider } from '../uncertainty.js';

const colorThemeRegistry = ColorTheme.createRegistry();
colorThemeRegistry.add(UncertaintyColorThemeProvider);
const sizeThemeRegistry = SizeTheme.createRegistry();
for (const p of Object.values(BuiltInSizeThemes)) sizeThemeRegistry.add(p as SizeTheme.Provider<any, any>);
const registries = { colorThemeRegistry, sizeThemeRegistry };

/** An atom whose B-factor differs by model. */
async function models(bFactors: number[]) {
  const pdb = bFactors
    .map(
      (b, i) =>
        `MODEL ${String(i + 1).padStart(8)}\nATOM      1  CA  ALA A   1      ${(i + 1).toFixed(3).padStart(6)}   0.000   0.000  1.00${b.toFixed(2).padStart(6)}           C\nENDMDL\n`,
    )
    .join('');
  const parsed = await parsePDB(pdb).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromPDB(parsed.result).run();
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
}

const themeOf = (structure: Structure) =>
  Theme.create(registries, { structure }, { colorTheme: { name: 'uncertainty' }, sizeTheme: { name: 'uniform' } });

describe('the colors by B-factor over frames', () => {
  it('are those of the frame shown', async () => {
    const frames = await models([10, 50, 90]);
    let structure = Structure.ofModel(frames[0]);
    const provider = SpacefillRepresentationProvider;
    const defaults = PD.getDefaultValues(provider.getParams(registries, structure));
    // the colors as the theme gives them
    const props = { ...defaults, smoothColors: { name: 'off' as const, params: {} } };
    const repr = provider.factory(registries, provider.getParams);
    const shown: Color[] = [];
    const expected: Color[] = [];
    for (const frame of frames) {
      structure = structure.remapModel(frame);
      const theme = themeOf(structure);
      repr.setTheme(theme);
      await repr.createOrUpdate(props, structure).run();
      const { array } = repr.renderObjects[0].values.tColor.ref.value as { array: SegmentedArray<Uint8Array> };
      const [r, g, b] = SegmentedArray.read(array, 0, 3);
      shown.push(Color.fromRgb(r, g, b));
      expected.push(
        theme.color.color(
          {
            kind: 'element-location',
            structure,
            unit: structure.units[0],
            element: structure.units[0].elements[0],
          } as any,
          false,
        ),
      );
    }
    expect(new Set(expected).size).toBe(3);
    expect(shown).toEqual(expected);
  });

  it('are not written again for frames of coordinates alone, whose B-factors are the same', async () => {
    const [model] = await models([10]);
    const frame = (i: number): Frame => ({
      elementCount: 1,
      time: Time(i, 'ps'),
      x: [i],
      y: [0],
      z: [0],
      xyzOrdering: { isIdentity: true },
    });
    const trajectory = ModelNs.trajectoryFromModelAndCoordinates(
      model,
      Coordinates.create([frame(0), frame(1)], Time(1, 'ps'), Time(0, 'ps')),
    );
    const [a, b] = [0, 1].map((i) => themeOf(Structure.ofModel(trajectory.getFrameAtIndex(i) as Model)).color);
    expect(ColorTheme.areEqual(a, b)).toBe(true);
  });
});
