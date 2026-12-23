/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { EveryLoci, type Loci } from '@molstar/model/model/loci';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Theme } from '@molstar/graphics/theme/theme';
import { PlaneImageParams, PlaneImageVisual } from '../visual/plane-image.js';

const Atoms = 4;

async function createStructure() {
  const lines = Array.from({ length: Atoms }, (_, i) => {
    const x = (4 * i).toFixed(3).padStart(8);
    return `ATOM  ${`${i + 1}`.padStart(5)}  CA  ALA A${`${i + 1}`.padStart(4)}    ${x}   0.000   0.000  1.00  0.00           C`;
  });
  const parsed = await parsePDB(`${lines.join('\n')}\nEND\n`).run();
  if (parsed.isError) throw new Error(parsed.message);
  const models = await trajectoryFromPDB(parsed.result).run();
  return Structure.ofModel(models.representative);
}

// an image past `MaxLayerEntries` atoms has its layers by instance, its markers by atom still (`geometry.md §3`)
describe('the layers of a plane image', () => {
  const theme: Theme = { color: ColorTheme.Empty, size: SizeTheme.Empty };
  const getOverpainted = async (byInstance: boolean, getLoci: (structure: Structure) => Loci) => {
    const structure = await createStructure();
    const visual = PlaneImageVisual(0);
    const props = PD.getDefaultValues(PlaneImageParams);
    await visual.createOrUpdate({ runtime: RuntimeContext.Synchronous }, theme, props, structure);
    const values = visual.renderObject!.values as any;
    // as so many atoms have it, without making them
    ValueCell.update(values.uLayerInstanceGranularity, byInstance);
    const loci = getLoci(structure);
    visual.setOverpaint({ kind: 'element-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } as never);
    visual.mark(loci, MarkerAction.Select);
    const overpaint: Uint8Array = values.tOverpaint.ref.value.array;
    const marker: Uint8Array = values.tMarker.ref.value.array;
    const result = {
      type: values.overpaintType.ref.value as string,
      on: Array.from({ length: Atoms }, (_, i) => overpaint[4 * i + 3] === 255),
      marked: Array.from({ length: Atoms }, (_, i) => marker[i] > 0),
    };
    visual.destroy();
    return result;
  };
  /** the third atom */
  const third = (structure: Structure) =>
    StructureElement.Loci(structure, [
      { unit: structure.units[0], indices: Interval.ofSingleton(2 as StructureElement.UnitIndex) },
    ]);

  it('go by atom', async () => {
    const { on, marked } = await getOverpainted(false, third);
    expect(on).toEqual([false, false, true, false]);
    expect(marked).toEqual([false, false, true, false]);
  });

  it('go by instance where the image has them so, its markers by atom', async () => {
    const { on, marked } = await getOverpainted(true, third);
    expect(on).toEqual([true, false, false, false]);
    expect(marked).toEqual([false, false, true, false]);
    // of all, the one instance alone
    expect((await getOverpainted(true, () => EveryLoci)).on).toEqual([true, false, false, false]);
  });
});
