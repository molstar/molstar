/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { CIF } from '@molstar/io/reader/cif';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { Bond, type ElementIndex, Model, Structure, StructureElement } from '@molstar/model/model/structure';
import { ArrayTrajectory } from '@molstar/model/model/structure/trajectory';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import type { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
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

async function themes(type: CustomModelProperty.Type) {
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

/** A model of two atoms (or none), of a sphere and a gaussian after them when asked, named by its entry. */
async function model(name: string, atoms: boolean, spheres: boolean, gaussians = false) {
  const loop = (category: string, fields: string, ...rows: string[]) =>
    rows.length ? ['loop_', ...fields.split(' ').map((f) => `_${category}.${f}`), ...rows] : [];
  const atom =
    'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x';
  const sphere = 'id entity_id seq_id_begin seq_id_end asym_id Cartn_x Cartn_y Cartn_z object_radius rmsf model_id';
  const text = [
    `data_${name}`,
    `_entry.id ${name}`,
    ...loop('entity', 'id type', '1 polymer'),
    ...loop(
      'atom_site',
      `${atom} Cartn_y Cartn_z auth_asym_id auth_seq_id pdbx_PDB_model_num`,
      ...(atoms ? [1, 2] : []).map((i) => `ATOM ${i} C CA ALA A 1 ${i} ${i * 3.8} 0.0 0.0 A ${i} 1`),
    ),
    ...(spheres
      ? [
          ...loop('ihm_model_list', 'model_id model_name assembly_id protocol_id representation_id', '1 . 1 1 1'),
          ...loop('ihm_sphere_obj_site', sphere, '1 1 1 2 E 20.0 0.0 0.0 3.0 1.0 1'),
        ]
      : []),
    ...(gaussians
      ? loop(
          'ihm_gaussian_obj_site',
          'id entity_id seq_id_begin seq_id_end asym_id mean_Cartn_x mean_Cartn_y mean_Cartn_z mass weight covariance_matrix[1][1] covariance_matrix[1][2] covariance_matrix[1][3] covariance_matrix[2][1] covariance_matrix[2][2] covariance_matrix[2][3] covariance_matrix[3][1] covariance_matrix[3][2] covariance_matrix[3][3] model_id',
          '1 1 3 4 E 40.0 0.0 0.0 1.0 1.0 1.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0 1.0 1',
        )
      : []),
    '',
  ].join('\n');
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative;
}

/** Values by entry and element, as their own colors; 0 without one. */
const Values: { [entry: string]: number[] } = { A: [1, 2], B: [3, 4], C: [5] };
const ByEntry = CustomElementProperty.create<number>({
  label: 'Value',
  name: 'test-value-by-entry',
  isApplicable: ({ entryId }) => entryId in Values,
  getData: ({ entryId }) => ({ value: new Map(Values[entryId].map((v, i) => [i as ElementIndex, v])) }),
  coloring: { getColor: (v) => Color(v), defaultColor: Color(0) },
  getLabel: (v) => `value ${v}`,
});

async function colored(...models: Model[]) {
  const structure = await Structure.ofTrajectory(new ArrayTrajectory(models), SyncRuntimeContext);
  const provider = ByEntry.colorThemeProvider!;
  await provider.ensureCustomProperties!.attach(context, { structure }, {});
  const theme = provider.factory({ structure }, {}) as ColorTheme<{}>;
  const locations = structure.units.flatMap((u) =>
    Array.from(u.elements, (e) => StructureElement.Location.create(structure, u, e)),
  );
  const labels = structure.units.flatMap((unit) =>
    Array.from(unit.elements, (_, i) => {
      const indices = OrderedSet.ofSingleton(i as StructureElement.UnitIndex);
      return ByEntry.labelProvider!.label(StructureElement.Loci(structure, [{ unit, indices }]));
    }),
  );
  return { structure, theme, colors: locations.map((l) => theme.color(l, false)), labels };
}

describe('the values of a custom element property', () => {
  it('are a model’s own: each model of a structure has its', async () => {
    const [a, b] = [await model('A', true, false), await model('B', true, false)];
    const { structure, theme, colors, labels } = await colored(a, b);
    expect(colors).toEqual([1, 2, 3, 4]);
    expect(labels).toEqual([1, 2, 3, 4].map((v) => `value ${v}`));
    // one it does not apply to is not asked for its values
    expect((await colored(await model('OTHER', true, false), b)).colors).toEqual([0, 0, 3, 4]);
    // back and forth
    const [first, second] = structure.units.map((u) => StructureElement.Location.create(structure, u, u.elements[0]));
    expect([first, second, first].map((l) => theme.color(l, false))).toEqual([1, 3, 1]);
  });

  it('color a half of a bond as its atom', async () => {
    const { structure, theme } = await colored(await model('B', true, false));
    const [unit] = structure.units;
    const half = (i: number, j: number) =>
      Bond.Location(structure, unit, i as StructureElement.UnitIndex, structure, unit, j as StructureElement.UnitIndex);
    expect([half(0, 1), half(1, 0)].map((l) => theme.color(l, false))).toEqual([3, 4]);
  });

  it('are not a coarse element’s beside atoms, and are one’s without', async () => {
    const beside = await colored(await model('A', true, true));
    expect(beside.colors).toEqual([1, 2, 0]);
    expect(beside.labels).toEqual(['value 1', 'value 2', undefined]);
    const alone = await colored(await model('C', false, true));
    expect(alone.colors).toEqual([5]);
    expect(alone.labels).toEqual(['value 5']);
    // a sphere's is not the gaussian's of the same index
    const both = await colored(await model('C', false, true, true));
    expect(both.structure.units).toHaveLength(2);
    expect(both.colors).toEqual([5, 0]);
  });
});

describe('the colors by a custom element property', () => {
  it('are others with another model beside, or once the values are read', async () => {
    const [a, b, c] = [await model('A', true, false), await model('B', true, false), await model('B', true, false)];
    const { theme } = await colored(a, b);
    expect(ColorTheme.areEqual(theme, (await colored(a, b)).theme)).toBe(true);
    expect(ColorTheme.areEqual(theme, (await colored(a, c)).theme)).toBe(false);
    const structure = Structure.ofModel(await model('A', true, false));
    const create = () => ByEntry.colorThemeProvider!.factory({ structure }, {}) as ColorTheme<{}>;
    const before = create();
    await ByEntry.propertyProvider.attach(context, structure.model);
    expect(ColorTheme.areEqual(before, create())).toBe(false);
  });

  it('of a value per frame are written again for each frame', async () => {
    const [a, b, c] = await themes('dynamic');
    expect(ColorTheme.areEqual(a, b)).toBe(false);
    expect(ColorTheme.areEqual(b, c)).toBe(false);
  });

  it.each(['static', 'per-model'] as const)('of a value the frames share, %s, are not', async (type) => {
    const [a, b, c] = await themes(type);
    expect(ColorTheme.areEqual(a, b)).toBe(true);
    expect(ColorTheme.areEqual(b, c)).toBe(true);
  });
});
