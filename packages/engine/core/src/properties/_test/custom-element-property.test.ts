/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { type ElementIndex, Model, Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import { CustomElementProperty } from '../custom-element-property.js';

const context = { runtime: SyncRuntimeContext, assetManager: {} as CustomProperty.Context['assetManager'] };

/** Three frames of one atom. */
async function frames() {
  const parsed = await parsePDB(
    'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n',
  ).run();
  if (parsed.isError) throw new Error(parsed.message);
  const model = (await trajectoryFromPDB(parsed.result).run()).representative;
  const frame = (i: number): Frame => ({
    elementCount: 1,
    time: Time(i, 'ps'),
    x: [i],
    y: [0],
    z: [0],
    xyzOrdering: { isIdentity: true },
  });
  const trajectory = Model.trajectoryFromModelAndCoordinates(
    model,
    Coordinates.create([0, 1, 2].map(frame), Time(1, 'ps'), Time(0, 'ps')),
  );
  return [0, 1, 2].map((i) => trajectory.getFrameAtIndex(i) as Model);
}

async function themes(type: 'static' | 'dynamic') {
  const { colorThemeProvider: provider } = CustomElementProperty.create<number>({
    label: 'Value',
    name: `test-value-${type}`,
    type,
    getData: (model) => ({ value: new Map([[0 as ElementIndex, Model.TrajectoryInfo.get(model).index]]) }),
    coloring: { getColor: (v) => Color(v + 1), defaultColor: Color(0) },
  });
  const made: ColorTheme<{}>[] = [];
  for (const model of await frames()) {
    const structure = Structure.ofModel(model);
    await provider!.ensureCustomProperties!.attach(context, { structure }, {});
    made.push(provider!.factory({ structure }, {}) as ColorTheme<{}>);
  }
  return made;
}

describe('the colors by a custom element property', () => {
  it('of a value per frame are written again for each frame', async () => {
    const [a, b, c] = await themes('dynamic');
    expect(ColorTheme.areEqual(a, b)).toBe(false);
    expect(ColorTheme.areEqual(b, c)).toBe(false);
  });

  it('of a value the frames share are not', async () => {
    const [a, b, c] = await themes('static');
    expect(ColorTheme.areEqual(a, b)).toBe(true);
    expect(ColorTheme.areEqual(b, c)).toBe(true);
  });
});
