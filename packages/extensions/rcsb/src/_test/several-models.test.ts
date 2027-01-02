// @vitest-environment jsdom
/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import { NullLocation } from '@molstar/model/model/location';
import { Bond, Model, Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import { hemeCif, framesOf, modelsOfCif, recordingAssets, structureOfModels } from '@molstar/struct-plugin/testing';
import { sphereCif, withSecondModel } from '@molstar/struct-plugin/testing-cifs';
import { DensityFitColorThemeProvider } from '../validation-report/color/density-fit.js';
import {
  GeometryQualityColorThemeProvider,
  NoIssuesColor,
  OneIssueColor,
  ThreeOrMoreIssuesColor,
  TwoIssuesColor,
} from '../validation-report/color/geometry-quality.js';
import { RandomCoilIndexColorThemeProvider } from '../validation-report/color/random-coil-index.js';
import { ValidationReportTracks } from '../struct/tracks.js';
import { Rcsb } from '../struct-plugin.js';
import { densityFitLabel, geometryQualityLabel, randomCoilIndexLabel } from '../validation-report/labels.js';
import { ClashesProvider, ValidationReport, ValidationReportProvider } from '../validation-report/prop.js';

// A structure of several models, of one file or of several: each by its own part of its own entry's report. XML needs
// the DOM's parser, hence jsdom.

const residue = (model: number, name: string, attributes: string, children = '') =>
  `<ModelledSubgroup model="${model}" icode=" " altcode=" " ${name} ${attributes}>${children}</ModelledSubgroup>`;
const clash = (atom: string, distance: number) => `<clash atom="${atom}" cid="1" clashmag="0.5" dist="${distance}"/>`;
const Met = 'chain="A" resname="MET" resnum="23" seq="M"';
const Hem = 'chain="A" resname="HEM" resnum="508" seq="."';
const Hoh = 'chain="B" resname="HOH" resnum="601" seq="."';

/** The first model's methionine: two issues, one a clash with the water, far from it; the second's: three, a clash of its own atoms. */
const ReportXml = `<?xml version="1.0" encoding="UTF-8"?>
<wwPDB-validation-information>
  <Entry pdbid="1tqn"><chemical_shift_list>
    <random_coil_index chain="A" rescode="MET" resnum="23" value="0.3"/>
  </chemical_shift_list></Entry>
  ${residue(1, Met, 'rsrz="1.5" rota="OUTLIER"', clash('SD', 24))}
  ${residue(1, Hem, 'rscc="0.9"')}
  ${residue(1, Hoh, '', clash('O', 24))}
  ${residue(2, Met, 'rsrz="0.1" rota="OUTLIER" rama="OUTLIER"', clash('N', 1.5) + clash('CA', 1.5))}
  ${residue(2, Hem, 'rscc="0.7"')}
</wwPDB-validation-information>`;

/** The fixture as an entry, its water away from the rest. */
const entry = (id: string) => hemeCif().replace(/HEME/g, id).replace(' 10.5 0.0 0.0 ', ' 30.0 0.0 0.0 ');

/** The one entry the server knows, and the address of a file that is none. */
function served(xml = ReportXml) {
  const assets = recordingAssets((url) => (/\/(1tqn|heme)_validation\.xml$/.test(url) ? xml : undefined));
  return { context: { runtime: SyncRuntimeContext, assetManager: assets().manager }, reads: assets.reads };
}

const Themes = {
  geometry: GeometryQualityColorThemeProvider,
  density: DensityFitColorThemeProvider,
  coil: RandomCoilIndexColorThemeProvider,
};
/** Of each theme, the colors of each model's methionine and heme, atoms and the halves of bonds from them. */
function colorsOf(structure: Structure) {
  const of = structure.models.map((m) => structure.units.filter((u) => u.model === m).slice(0, 2));
  return Object.values(Themes).map((provider) => {
    const color = provider.factory({ structure }, provider.defaultValues as never).color as LocationColor;
    const missing = color(NullLocation, false);
    return of.map((units) =>
      units.map((u) => {
        const atom = color(StructureElement.Location.create(structure, u, u.elements[0]), false);
        const other = structure.units.find((o) => o.model !== u.model) ?? u;
        expect(color(Bond.Location(structure, u, 0 as never, structure, other, 0 as never), false)).toBe(atom);
        return atom === missing ? undefined : atom;
      }),
    );
  });
}

describe('RCSB validation report, several models', () => {
  afterEach(() => {
    vi.restoreAllMocks();
  });

  it('the themes: each model of a file by its own, one download', async () => {
    const { context, reads } = served();
    const structure = await structureOfModels(...(await modelsOfCif(withSecondModel(entry('1TQN')))));
    for (const { ensureCustomProperties } of Object.values(Themes))
      await ensureCustomProperties!.attach(context, { structure });
    expect(reads).toHaveLength(1);
    const [geometry, density, coil] = colorsOf(structure);
    expect(geometry.map(([met]) => met)).toEqual([TwoIssuesColor, ThreeOrMoreIssuesColor]);
    expect(density.flat()).not.toContain(undefined);
    expect(new Set(density.flat()).size).toBe(4);
    // the index is of the residue in every model
    expect(coil[0][0]).toBeDefined();
    expect(coil[1]).toEqual(coil[0]);
    // what either model's has can be left out
    const { ignore } = Themes.geometry.getParams({ structure });
    expect(ignore.options.map(([kind]) => kind)).toEqual(['rotamer-outlier', 'clash', 'ramachandran-outlier']);
  });

  it('the themes: of two files, one without a report or not of the PDB', async () => {
    const { context, reads } = served();
    const [[known], [unknown], [none]] = [
      await modelsOfCif(entry('1TQN')),
      await modelsOfCif(entry('2ABC')),
      await modelsOfCif(hemeCif()),
    ];
    const { attach } = Themes.geometry.ensureCustomProperties!;
    for (const other of [unknown, none]) {
      for (const order of [
        [other, known],
        [known, other],
      ]) {
        const structure = await structureOfModels(...order);
        await attach(context, { structure });
        const [geometry] = colorsOf(structure);
        expect(geometry.map(([met]) => met)).toEqual(order.map((m) => (m === known ? TwoIssuesColor : undefined)));
      }
    }
    const asked = () => reads.filter((url) => url.includes('2abc')).length;
    expect(asked()).toBe(1);
    // not one of them: the service's error
    await expect(attach(context, { structure: await structureOfModels(unknown) })).rejects.toThrow(/Not served/);
    expect(asked()).toBe(2);
    expect(reads.some((url) => url.includes('heme'))).toBe(false);
  });

  it('the themes: where any model has a report to ask for', async () => {
    const of = async (method: string) => (await modelsOfCif(`${entry('1TQN')}_exptl.method '${method}'\n`))[0];
    const [none] = await modelsOfCif(hemeCif());
    const stubs = new Map(Rcsb.stub.themes!.map((t) => [t.name, t]));
    const applies = async (...models: Model[]) => {
      const structure = await structureOfModels(...models);
      const themes = Object.values(Themes).map((t) => t.isApplicable({ structure }));
      // as the Struct* part says before it loads
      expect(Object.values(Themes).map((t) => stubs.get(t.name)!.applies!(structure))).toEqual(themes);
      return themes;
    };
    const [xray, nmr] = [await of('X-RAY DIFFRACTION'), await of('SOLUTION NMR')];
    for (const [model, expected] of [
      [xray, [true, true, false]],
      [nmr, [true, false, true]],
    ] as const) {
      expect(await applies(model, none)).toEqual(expected);
      expect(await applies(none, model)).toEqual(expected);
    }
    expect(await applies(none)).toEqual([false, false, false]);
  });

  it('the tracks: of two files, one without a report or not of the PDB; one read for them all', async () => {
    const { context, reads } = served();
    const [known, second] = await modelsOfCif(withSecondModel(entry('1TQN')));
    const [[unknown], [none]] = [await modelsOfCif(entry('2ABC')), await modelsOfCif(hemeCif())];
    const prepare = (data: Structure) =>
      ValidationReportTracks.map((t) => t.prepare!({ structure: 's', data, assets: context.assetManager }));
    const structure = await structureOfModels(none, unknown, known, second);
    const versions = () => ValidationReportTracks.map((t) => t.version!({ structure: 's', data: structure } as never));
    const before = versions();
    await Promise.all(prepare(structure));
    // drawn again, though the first has no report
    versions().forEach((v, i) => expect(v).not.toBe(before[i]));
    expect(structure.models.map((m) => !!ValidationReportProvider.get(m).value)).toEqual([false, false, true, true]);
    const files = () => ['heme', '2abc', '1tqn'].map((id) => reads.filter((url) => url.includes(id)).length);
    expect(files()).toEqual([0, 1, 1]);
    // the hover lines are said, by one reference a model (counted together in a file)
    const isReferenced = (m: Model) => m.customProperties.hasReference(ValidationReportProvider.descriptor);
    expect(structure.models.every(isReferenced)).toBe(true);
    for (const m of [known, second]) {
      expect(isReferenced(m)).toBe(true);
      ValidationReportProvider.ref(m, false);
    }
    expect(isReferenced(known)).toBe(false);
    // read: nothing to wait for; what is without a report is not asked for again
    // (a track that always had something to read would have the others described again, and they it, without end)
    expect(prepare(await structureOfModels(none, known))).toEqual([undefined, undefined, undefined]);
    expect(prepare(structure)).toEqual([undefined, undefined, undefined]);
    expect(files()).toEqual([0, 1, 1]);
    // alone it fails, named
    await expect(Promise.all(prepare(await structureOfModels(unknown, none)))).rejects.toThrow(
      /Could not get the validation report of "2ABC" from RCSB PDB: .*Not served/,
    );
  });

  it('the tracks of two structures of one model (two assemblies) at once: one read', async () => {
    const { context } = served();
    const [model] = await modelsOfCif(entry('1TQN'));
    const attach = vi.spyOn(ValidationReportProvider, 'attach');
    const [track] = ValidationReportTracks;
    const read = async (structure: string) =>
      track.prepare!({ structure, data: await structureOfModels(model), assets: context.assetManager });
    await Promise.all([read('a'), read('b')]);
    expect(attach).toHaveBeenCalledTimes(1);
    expect(ValidationReportProvider.get(model).value).toBeDefined();
  });

  it('a track of what a theme has read: its hover line is said too', async () => {
    const { context } = served();
    const [model] = await modelsOfCif(entry('1TQN'));
    const data = await structureOfModels(model);
    await ValidationReportProvider.attach(context, model);
    const [track] = ValidationReportTracks;
    await track.prepare!({ structure: 's', data, assets: context.assetManager });
    expect(model.customProperties.hasReference(ValidationReportProvider.descriptor)).toBe(true);
    expect(track.prepare!({ structure: 's', data, assets: context.assetManager })).toBeUndefined();
  });

  it('an outlier of each kind: in the line of its atoms, the colors of a ligand’s, the count of the residue', async () => {
    const atoms = (...names: string[]) => names.map((name, i) => `atom${i}="${name}"`).join(' ');
    const bond = `<bond-outlier ${atoms('N', 'CA')} mean="1" stdev="1" obs="2" z="5" link="no"/>`;
    const angle = `<angle-outlier ${atoms('CA', 'C', 'O')} mean="1" stdev="1" obs="2" z="5" link="no"/>`;
    const mogBond = '<mog-bond-outlier atoms="FE,CHA" mean="1" stdev="1" obsval="2" Zscore="5" mindiff="1"/>';
    const mogAngle = '<mog-angle-outlier atoms="CHA,CHA,CHA" mean="1" stdev="1" obsval="2" Zscore="5" mindiff="1"/>';
    const { context } = served(
      `<r><Entry pdbid="1tqn"/>${residue(1, Met, '', bond + angle)}${residue(1, Hem, '', mogBond + mogAngle)}</r>`,
    );
    const structure = Structure.ofModel((await modelsOfCif(entry('1TQN')))[0]);
    await Themes.geometry.ensureCustomProperties!.attach(context, { structure });
    const [met, hem] = structure.units;
    const line = (unit: Unit, i: number) =>
      geometryQualityLabel(StructureElement.Loci(structure, [{ unit, indices: OrderedSet.ofSingleton(i as never) }]));
    const said = (unit: Unit) =>
      [...unit.elements.keys()].map(
        (i) =>
          line(unit, i)!
            .match(/[\w-]+(?=-outlier)/g)
            ?.sort()
            .join('+') ?? 'none',
      );
    expect(said(met)).toEqual(['bond', 'angle+bond', 'angle', 'angle', 'none']);
    expect(said(hem)).toEqual(['mog-bond', 'mog-angle+mog-bond']);
    // a ligand's atoms each by its own, a polymer's by the residue's
    const { color } = Themes.geometry.factory({ structure }, Themes.geometry.defaultValues) as { color: LocationColor };
    const colors = (unit: Unit) =>
      Array.from(unit.elements, (e) => color(StructureElement.Location.create(structure, unit, e), false));
    expect(colors(met)).toEqual(Array(5).fill(TwoIssuesColor));
    expect(colors(hem)).toEqual([OneIssueColor, TwoIssuesColor]);
    const { issueCount } = ValidationReport.symbols;
    const count = (unit: Unit) =>
      (issueCount.fn as Function)({ element: StructureElement.Location.create(structure, unit, unit.elements[0]) });
    expect(structure.units.map(count)).toEqual([2, 2, 0]);
  });

  it('the frames of a trajectory of coordinates: by the report of the model they move, one theme', async () => {
    const { context, reads } = served();
    const [, model] = await modelsOfCif(withSecondModel(entry('1TQN')));
    // a frame's read first
    const structures = [...framesOf(model), model].map((m) => Structure.ofModel(m));
    for (const provider of Object.values(Themes)) {
      const themes: ColorTheme<any>[] = [];
      for (const structure of structures) {
        await provider.ensureCustomProperties!.attach(context, { structure });
        themes.push(provider.factory({ structure }, provider.defaultValues as never) as never);
      }
      expect(themes.map((t) => ColorTheme.areEqual(themes[0], t))).toEqual([true, true, true, true]);
    }
    const colors = structures.map(colorsOf);
    expect(colors[0][0]).toEqual([[ThreeOrMoreIssuesColor, NoIssuesColor]]);
    expect(colors.slice(1)).toEqual([colors[0], colors[0], colors[0]]);
    expect(reads).toHaveLength(1);
  });

  it('the labels: none of a coarse element; of a report given by hand', async () => {
    const { context } = served();
    const labelsOf = (structure: Structure) =>
      structure.units.map((unit) => {
        const loci = StructureElement.Loci(structure, [{ unit, indices: OrderedSet.ofSingleton(0 as never) }]);
        return [geometryQualityLabel(loci), densityFitLabel(loci), randomCoilIndexLabel(loci)].filter((l) => l);
      });
    const beside = Structure.ofModel((await modelsOfCif(entry('1TQN') + sphereCif))[0]);
    // (given by hand: no report is asked for an integrative file, nor for one not of the PDB)
    const none = Structure.ofModel((await modelsOfCif(entry('HEME')))[0]);
    for (const structure of [beside, none]) {
      await ValidationReportProvider.attach(context, structure.model);
      expect(labelsOf(structure).flat()).toEqual([]);
      await Themes.geometry.ensureCustomProperties!.attach(context, { structure });
      const labels = labelsOf(structure);
      expect(labels[0]).toHaveLength(3);
      structure.units.forEach((u, i) => expect(Unit.isAtomic(u) || labels[i].length === 0).toBe(true));
      await ClashesProvider.attach(context, structure);
      expect(ClashesProvider.get(structure).value!.interUnit.edgeCount).toBeGreaterThan(0);
    }
    expect(beside.units.some((u) => !Unit.isAtomic(u))).toBe(true);
  });

  it('the clashes: of each model its own', async () => {
    const { context } = served();
    const structure = await structureOfModels(...(await modelsOfCif(withSecondModel(entry('1TQN')))));
    await ClashesProvider.attach(context, structure);
    const { intraUnit, interUnit } = ClashesProvider.get(structure).value!;
    const [first, second] = structure.models.map((m) => structure.units.filter((u) => u.model === m).map((u) => u.id));
    /** The atoms of a unit with a clash in it. */
    const clashing = (id: number) =>
      [...structure.unitMap.get(id).elements.keys()].filter(
        (i) => intraUnit.get(id).getVertexEdgeCount(i as never) > 0,
      );
    expect(first.map(clashing)).toEqual([[], [], []]);
    expect(second.map(clashing)).toEqual([[0, 1], [], []]);
    const pairs = new Set(interUnit.edges.map((e) => [e.unitA, e.unitB].sort((a, b) => a - b).join()));
    expect([...pairs]).toEqual([`${first[0]},${first[2]}`]);
  });

  it('the clashes: none of a model without a report, beside one with', async () => {
    const { context } = served();
    const structure = await structureOfModels((await modelsOfCif(hemeCif()))[0], (await modelsOfCif(entry('1TQN')))[0]);
    await ClashesProvider.attach(context, structure);
    const { intraUnit, interUnit } = ClashesProvider.get(structure).value!;
    expect(structure.units.map((u) => intraUnit.get(u.id).edgeCount)).toEqual(structure.units.map(() => 0));
    const clashing = new Set(interUnit.edges.map((e) => structure.unitMap.get(e.unitA).model));
    expect([...clashing]).toEqual([structure.models[1]]);
    expect(ValidationReportProvider.get(structure.models[0]).value).toBeUndefined();
    // with no report at all it is said why
    const none = await structureOfModels((await modelsOfCif(hemeCif()))[0]);
    await expect(ClashesProvider.attach(context, none)).rejects.toThrow('no validation report for "HEME"');
  });
});
