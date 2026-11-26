/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Representation } from '@molstar/graphics/repr/representation';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { cif1cbs } from '../../../engine/_test/fixture.js';
import type { Granularity } from '../../../selection/types.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, click, hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// All instances (plugin › Interaction › Granularity; v5's and Prism's): the level in every instance of a structure of
// several (1CBS's crystal mates), lit by the hover and selected by a click.
let p: PointerTestPlugin;
let mates: Structure;
let matesRef: string;
const marks: [Representation.Loci, MarkerAction][] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
  const standIn = standInCanvasHost();
  (standIn.canvas3d as { mark: unknown }).mark = (l: Representation.Loci, a: MarkerAction) => marks.push([l, a]);
  await p.plugin.attachCanvas(standIn.host);
  const e = p.engine;
  const data = await e.builders.data.rawData({ data: cif1cbs(), label: 'mates' });
  const model = await e.builders.structure.createModel(await e.builders.structure.parseTrajectory(data, 'mmcif'));
  const s = await e.builders.structure.createStructure(model, {
    name: 'symmetry',
    params: { ijkMin: Vec3.create(-1, 0, 0), ijkMax: Vec3.create(1, 0, 0) },
  } as never);
  await p.settle();
  matesRef = s.ref;
  mates = s.obj!.data;
});
afterAll(() => p.dispose());

const same = (a: Loci | undefined, b: StructureElement.Loci) =>
  !!a && StructureElement.Loci.is(a) && StructureElement.Loci.areEqual(a, b);

describe('All instances', () => {
  for (const [level, engine] of [
    ['element-instances', 'elementInstances'],
    ['residue-instances', 'residueInstances'],
    ['chain-instances', 'chainInstances'],
  ] as const) {
    it(`${level}: the hover and a click take the level in every instance`, async () => {
      await p.run('selection.set-granularity', { level: level as Granularity });
      await p.run('selection.clear').catch(() => undefined);
      const pick = atomLoci(mates, 50);
      const expected = Loci.normalize(pick, engine) as StructureElement.Loci;
      // more than one instance: the level's atoms are in several units
      expect(expected.elements.length).toBeGreaterThan(1);
      marks.length = 0;
      hover(p.engine, { current: { loci: pick }, buttons: 0, button: 0, modifiers: ModifiersKeys.None });
      await p.settle();
      expect(same(marks.filter(([, a]) => a === MarkerAction.Highlight).at(-1)?.[0].loci, expected)).toBe(true);
      hover(p.engine, Leave);
      p.plugin.input.forget();
      click(p.engine, pick);
      await p.settle();
      expect(same(p.models.selection.parts.value.get(matesRef), expected)).toBe(true);
    });
  }
});
