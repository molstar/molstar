/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it } from 'vitest';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { type Model, Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model as ModelNs } from '@molstar/model/model/structure/model';
import { ColorTheme } from '../../color.js';
import { PartialChargeColorThemeProvider } from '../partial-charge.js';

// docking poses: of the same atoms, so colors are kept where the themes are equal
it('a model with other partial charges is colored again, a frame that moves it is not', async () => {
  const model = (q: number, i: number) =>
    `MODEL ${i + 1}\nATOM      1  C1  LIG A   1       1.000   0.000   0.000  1.00  0.00    ${q.toFixed(3).padStart(6)} C \nENDMDL\n`;
  const parsed = await parsePDB([-0.9, 0.9].map(model).join(''), 'T', 'pdbqt').run();
  if (parsed.isError) throw new Error(parsed.message);
  const poses = await trajectoryFromPDB(parsed.result).run();
  const themeOf = (m: Model) =>
    PartialChargeColorThemeProvider.factory(
      { structure: Structure.ofModel(m) },
      PartialChargeColorThemeProvider.defaultValues as any,
    );
  const [a, b] = [0, 1].map((i) => poses.getFrameAtIndex(i) as Model);
  expect(a.atomicHierarchy).toBe(b.atomicHierarchy);
  expect(ColorTheme.areEqual(themeOf(a), themeOf(b))).toBe(false);

  const frame: Frame = {
    elementCount: 1,
    time: Time(0, 'ps'),
    x: [2],
    y: [0],
    z: [0],
    xyzOrdering: { isIdentity: true },
  };
  const moved = ModelNs.trajectoryFromModelAndCoordinates(b, Coordinates.create([frame], Time(1, 'ps'), Time(0, 'ps')));
  expect(ColorTheme.areEqual(themeOf(b), themeOf(moved.getFrameAtIndex(0) as Model))).toBe(true);
});
