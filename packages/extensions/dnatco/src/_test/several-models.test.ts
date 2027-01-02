/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { beforeAll, describe, expect, it } from 'vitest';
import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type GraphicsRenderObject, getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { RepresentationContext } from '@molstar/graphics/repr/representation';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { UniformSizeThemeProvider } from '@molstar/graphics/theme/size/uniform';
import { Theme } from '@molstar/graphics/theme/theme';
import { Loci } from '@molstar/model/model/loci';
import { type Model, Structure, StructureElement } from '@molstar/model/model/structure';
import { framesOf, modelsOfCif, recordingAssets, structureOfModels } from '@molstar/struct-plugin/testing';
import { ErrorColor } from '../color.js';
import { ConfalPyramidsColorThemeProvider } from '../confal-pyramids/color.js';
import { ConfalPyramidsProvider } from '../confal-pyramids/property.js';
import { ConfalPyramidsRepresentationProvider } from '../confal-pyramids/representation.js';
import { NtCTubeColorThemeProvider } from '../ntc-tube/color.js';
import { NtCTubeProvider } from '../ntc-tube/property.js';
import { NtCTubeRepresentationProvider } from '../ntc-tube/representation.js';
import { stepAt } from '../struct/track.js';
import type { DnatcoTypes } from '../types.js';
import { Away, twoModelsCif, withoutSteps } from './cifs.js';

// A structure of several models, of one file or of several, and the frames of a trajectory: each drawn by the steps of
// its own model.

const context = { runtime: SyncRuntimeContext, assetManager: recordingAssets(() => undefined)().manager };

const colorThemeRegistry = ColorTheme.createRegistry();
colorThemeRegistry.add(ConfalPyramidsColorThemeProvider);
colorThemeRegistry.add(NtCTubeColorThemeProvider);
const sizeThemeRegistry = SizeTheme.createRegistry();
sizeThemeRegistry.add(UniformSizeThemeProvider);
const registries = { colorThemeRegistry, sizeThemeRegistry };

/** Of each view, the groups a step is drawn with. */
const Views = {
  pyramids: {
    provider: ConfalPyramidsRepresentationProvider,
    property: ConfalPyramidsProvider,
    theme: 'confal-pyramids',
    groups: 2,
  },
  tube: { provider: NtCTubeRepresentationProvider, property: NtCTubeProvider, theme: 'ntc-tube', groups: 4 },
} as const;
type View = keyof typeof Views;
const views = Object.keys(Views) as View[];

/** A view of a structure, made as the engine makes it: its steps read, then drawn. */
async function draw(view: View, structure: Structure) {
  const { provider, theme } = Views[view];
  expect(provider.isApplicable(structure)).toBe(true);
  await provider.ensureCustomProperties!.attach(context, structure);
  const repr = provider.factory({ ...registries } as RepresentationContext, provider.getParams as never);
  repr.setTheme(
    Theme.create(
      registries as never,
      { structure },
      { colorTheme: { name: theme, params: {} }, sizeTheme: { name: 'uniform', params: { value: 2 } } },
    ),
  );
  await repr.createOrUpdate(PD.getDefaultValues(provider.getParams(registries as never, structure)), structure).run();
  return repr;
}
type Drawn = Awaited<ReturnType<typeof draw>>;

/** The objects of a view, those of its units one by one where they are merged, with what picks each. */
const objectsOf = (repr: Drawn) =>
  repr.renderObjects.flatMap((o) => {
    if (!isMergedRenderObject(o)) return [{ object: o, objectId: o.id, instanceId: 0 }];
    const { instanceBases } = o.merged.segments;
    return getMergedMembers(o).map((object, k) => ({ object, objectId: o.id, instanceId: instanceBases[k] }));
  });

/** The groups an object has vertices of. */
function groupsOf({ values }: GraphicsRenderObject): number[] {
  const { aGroup, uVertexCount } = values as any;
  return [...new Set(Array.from(aGroup.ref.value as ArrayLike<number>).slice(0, uVertexCount.ref.value))];
}

/** Whether all its vertices have a position. */
function isSomewhere({ values }: GraphicsRenderObject): boolean {
  const { aPosition, uVertexCount } = values as any;
  return (aPosition.ref.value as Float32Array).subarray(0, uVertexCount.ref.value * 3).every(Number.isFinite);
}

/** What is picked of each object's first instance: its steps, each with the loci of a group of it. */
function picked(repr: Drawn, view: View) {
  return objectsOf(repr).map(({ object, objectId, instanceId }) => {
    const steps = new Map<DnatcoTypes.Step, Loci>();
    for (const groupId of groupsOf(object)) {
      const loci = repr.getLoci({ objectId, instanceId, groupId }) as Loci;
      if (loci.kind !== 'data-loci') throw new Error(`Nothing picked of group ${groupId}`);
      steps.set((loci.data as DnatcoTypes.Step[])[Math.floor(groupId / Views[view].groups)], loci);
    }
    return steps;
  });
}
/** The steps of each object: the numbers of the models they are of, and how many. */
const summary = (repr: Drawn, view: View): [string, number][] =>
  picked(repr, view).map((steps) => {
    const of = [...new Set([...steps.keys()].map((s) => s.PDB_model_number))];
    return [of.join(), steps.size];
  });

const Cif = readFileSync(new URL('../../../../../data/examples/1bna_confal_pyramids.cif', import.meta.url), 'utf8');

describe('DNATCO, several models', () => {
  let alike: Model[];
  /** Each with static data of its own: their atoms differ. */
  let models: Model[];
  let plain: Model;
  let whole: Structure;
  beforeAll(async () => {
    alike = await modelsOfCif(twoModelsCif(Cif));
    models = await modelsOfCif(twoModelsCif(Cif, true));
    [plain] = await modelsOfCif(withoutSteps(Cif));
    whole = await structureOfModels(...models);
  });
  // two strands of eleven steps each, a model
  const Both = [
    ['1', 11],
    ['1', 11],
    ['2', 11],
    ['2', 11],
  ];
  const some = (drawn: [string, number][]) => drawn.filter(([, count]) => count > 0);

  it.each(views)('the %s: each model of a file by its own steps', async (view) => {
    expect(some(summary(await draw(view, await structureOfModels(...alike)), view))).toEqual(Both);
    const repr = await draw(view, whole);
    expect(some(summary(repr, view))).toEqual(Both);
    // its classes are those the file gives that model: the second's are the first's in reverse
    const classes = picked(repr, view).flatMap((steps) => [...steps.keys()].map((s) => s.NtC));
    expect(classes.slice(22)).toEqual(classes.slice(0, 22).reverse());
    // and each group of a step has a color of its own
    for (const { object } of objectsOf(repr)) {
      const { array } = (object.values as any).tColor.ref.value;
      for (const g of groupsOf(object)) expect(Color.fromArray(array, g * 3)).not.toBe(ErrorColor);
    }
  });

  it.each(views)('the %s: of a structure no model of which stands for it', async (view) => {
    const structure = Structure.create(whole.units);
    expect(() => structure.model).toThrow();
    expect(some(summary(await draw(view, structure), view))).toEqual(Both);
  });

  it.each(views)('the %s: of two files, one without steps, whichever is first', async (view) => {
    for (const order of [
      [plain, models[1]],
      [models[1], plain],
    ]) {
      const repr = await draw(view, await structureOfModels(...order));
      expect(some(summary(repr, view))).toEqual(Both.slice(2));
    }
  });

  it.each(views)('the %s: the frames of a trajectory by the steps of the model they move', async (view) => {
    // (not `models[1]`: a later model whose atoms differ gets no coordinates, the model package's TODO)
    for (const [moved, its] of [
      [models[0], Both.slice(0, 2)],
      [alike[1], Both.slice(2)],
    ] as const) {
      for (const frame of framesOf(moved)) {
        const repr = await draw(view, Structure.ofModel(frame));
        expect(some(summary(repr, view))).toEqual(its);
        expect(objectsOf(repr).every(({ object }) => isSomewhere(object))).toBe(true);
      }
    }
  });

  it.each(views)('the %s: references the steps of each model, and gives back each', async (view) => {
    const { ensureCustomProperties } = Views[view].provider;
    const structure = await structureOfModels(...(await modelsOfCif(twoModelsCif(Cif, true))));
    const { descriptor } = Views[view].property;
    const referenced = () => structure.models.map((m) => m.customProperties.hasReference(descriptor));
    // read when it is done, not some time after
    await ensureCustomProperties!.attach(context, structure);
    expect(structure.models.map((m) => Views[view].property.get(m).value?.data !== undefined)).toEqual([true, true]);
    expect(referenced()).toEqual([true, true]);
    ensureCustomProperties!.detach(structure);
    expect(referenced()).toEqual([false, false]);
  });

  it('the track and the hover line: a frame’s step is that of the model it moves', () => {
    const first = (model: Model) => {
      const structure = Structure.ofModel(model);
      return StructureElement.Location.create(structure, structure.units[0], structure.units[0].elements[0]);
    };
    const [one, two] = models.map((m) => stepAt(first(m)));
    expect([one, two].map((s) => s?.PDB_model_number)).toEqual([1, 2]);
    for (const frame of framesOf(models[1])) expect(stepAt(first(frame))).toBe(two);
  });

  it('a segment of the tube is where its model is, and in its copy', async () => {
    const repr = await draw('tube', whole);
    const [first, second] = [0, 1].map((m) => {
      const steps = picked(repr, 'tube').filter((s) => [...s.keys()][0]?.PDB_model_number === m + 1);
      return Loci.getBoundingSphere([...steps[0].values()][0])!.center;
    });
    expect(Vec3.distance(first, second)).toBeCloseTo(Away, 1);

    const moved = Mat4.fromTranslation(Mat4(), Vec3.create(0, 50, 0));
    const builder = Structure.Builder();
    for (const unit of Structure.ofModel(models[0]).units) {
      builder.addWithOperator(unit, SymmetryOperator.Default);
      builder.addWithOperator(unit, SymmetryOperator.create('moved', moved));
    }
    const copies = await draw('tube', builder.getStructure());
    const [{ object, objectId, instanceId }] = objectsOf(copies);
    const [groupId] = groupsOf(object);
    const centers = [0, 1].map(
      (i) => Loci.getBoundingSphere(copies.getLoci({ objectId, instanceId: instanceId + i, groupId }) as Loci)!.center,
    );
    expect(Vec3.sub(Vec3(), centers[1], centers[0]).map(Math.round)).toEqual([0, 50, 0]);
  });

  it('a segment of the tube marks its own file’s only', async () => {
    const [other] = await modelsOfCif(Cif);
    const repr = await draw('tube', await structureOfModels(models[0], other));
    const [loci] = [
      ...picked(repr, 'tube')
        .find((s) => s.size > 0)!
        .values(),
    ];
    expect(repr.mark(loci, MarkerAction.Highlight)).toBe(true);
    const marked = objectsOf(repr).map(({ object }) => {
      const { array } = (object.values as any).tMarker.ref.value;
      return groupsOf(object).filter((g) => array[g] !== 0);
    });
    // the first step's, of the first strand alone
    expect(marked.filter((groups) => groups.length > 0)).toEqual([[0, 1, 2, 3]]);
  });
});
