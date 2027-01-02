/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author tlmreact
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Column } from '@molstar/core/data/db';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { type MmcifFormat, trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { type Location, NullLocation } from '@molstar/model/model/location';
import {
  Bond,
  type ElementIndex,
  Model,
  type ResidueIndex,
  Structure,
  StructureElement,
  Unit,
} from '@molstar/model/model/structure';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { framesOf, structureOfModels } from '@molstar/struct-plugin/testing';
import { hemeCif, sphereCif } from '@molstar/struct-plugin/testing-cifs';
import { plddtColor } from '../quality-assessment/plddt-bands.js';
import { QualityAssessment, QualityAssessmentProvider } from '../quality-assessment/prop.js';
import { PLDDTConfidenceColorThemeProvider } from '../quality-assessment/color/plddt.js';
import { plddtAt } from '../struct/quality.js';
import { QmeanScoreColorThemeProvider } from '../quality-assessment/color/qmean.js';

// A residue in each band (very high, confident, low, very low), the B-factor 0 so a score read from it would be Very
// low everywhere.
const Scores = [95, 80, 60, 40];

/** The ids of the two metrics. */
const Ids = { pLDDT: 1, qmean: 2 };
/** A residue's QMEAN, beside its pLDDT. */
const qmeanOf = (score: number) => (score - 1) / 100;
/** The rows of a model's scores, both metrics', numbered from `first`. */
const localRows = (first: number, model: number, scores: number[], divisor: number, ids = Ids) =>
  [scores.map((s) => `${ids.pLDDT} ${s / divisor}`), scores.map((s) => `${ids.qmean} ${qmeanOf(s)}`)].flatMap(
    (rows, m) => rows.map((r, i) => `${first + m * scores.length + i} ${model} A ${i + 1} ALA ${r}`),
  );

/**
 * A model of one CA a residue and a CB of the last, its pLDDT a local metric of `type`, the scores divided by `divisor`,
 * and a QMEAN.
 */
function cif(type: string, divisor: number, ids = Ids) {
  const atoms = Scores.map(
    (_, i) => `ATOM ${i + 1} C CA ALA A 1 ${i + 1} ${(i * 3.8).toFixed(1)} 0.0 0.0 0 ${i + 1} A 1`,
  );
  return [
    'data_TEST',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['id', 'name', 'type', 'mode'].map((f) => `_ma_qa_metric.${f}`),
    `${ids.pLDDT} pLDDT '${type}' local`,
    `${ids.qmean} QMEANDisCo 'normalized score' local`,
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id'])
      .concat(['pdbx_PDB_model_num'])
      .map((f) => `_atom_site.${f}`),
    ...atoms,
    // its B-factor of another band than the other atoms'
    'ATOM 5 C CB ALA A 1 4 11.4 1.5 0.0 75 4 A 1',
    'loop_',
    ...['ordinal_id', 'model_id', 'label_asym_id', 'label_seq_id', 'label_comp_id', 'metric_id', 'metric_value'].map(
      (f) => `_ma_qa_metric_local.${f}`,
    ),
    ...localRows(1, 1, Scores, divisor, ids),
    '',
  ].join('\n');
}

async function getTrajectory(text: string) {
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
}

async function getStructure(type: string, divisor: number, text = cif(type, divisor)) {
  const model = (await getTrajectory(text)).representative;
  const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
  await QualityAssessmentProvider.attach(context, model, void 0, true);
  return Structure.ofModel(model);
}

/** The theme's color of each residue, with the metric chosen in its params or the provider's default values (none). */
function colorsOf(structure: Structure, props: 'params' | 'defaults') {
  const values =
    props === 'params'
      ? PD.getDefaultValues(PLDDTConfidenceColorThemeProvider.getParams({ structure }))
      : PLDDTConfidenceColorThemeProvider.defaultValues;
  const theme = PLDDTConfidenceColorThemeProvider.factory({ structure }, values);
  const location = StructureElement.Location.create(structure);
  const unit = structure.units[0];
  location.unit = unit;
  return Array.from(unit.elements, (e) => {
    location.element = e;
    return theme.color(location, false);
  });
}

// the last residue's two atoms
const Expected = [...Scores, Scores[3]].map((s) => Color(plddtColor(s)));

/** The theme's own metric. */
const metricOf = (provider: ColorTheme.Provider<any, any>) =>
  provider.name === QmeanScoreColorThemeProvider.name ? Ids.qmean : Ids.pLDDT;

describe('pLDDT and QMEAN colors', () => {
  const color = (theme: unknown, location: Location) => (theme as ColorTheme<any>).color(location, false);
  const providers: ColorTheme.Provider<any, any>[] = [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider];

  it.each(providers)('$name: none for a coarse element; a half of a bond as its atom', async (provider) => {
    const structure = await getStructure('', 0, cif('pLDDT in [0,1]', 100) + sphereCif);
    const theme = provider.factory({ structure }, { metricId: metricOf(provider) });
    const [atoms, spheres] = structure.units;
    expect([atoms, spheres].map((u) => Unit.isAtomic(u))).toEqual([true, false]);
    const at = (unit: Unit, i: number) => StructureElement.Location.create(structure, unit, unit.elements[i]);
    const none = color(theme, NullLocation);
    expect(color(theme, at(spheres, 0))).toBe(none);
    expect(color(theme, at(atoms, 0))).not.toBe(none);

    const index = (i: number) => i as StructureElement.UnitIndex;
    const halves = [0, 2].map((i) =>
      color(theme, Bond.Location(structure, atoms, index(i), structure, atoms, index(2 - i))),
    );
    expect(halves).toEqual([0, 2].map((i) => color(theme, at(atoms, i))));
    expect(halves[0]).not.toBe(halves[1]);
  });

  it.each(providers)('$name: the metric chosen; other scores are another theme', async (provider) => {
    const structure = await getStructure('pLDDT in [0,1]', 100);
    const quality = QualityAssessmentProvider.get(structure.models[0]).value!;
    const id = metricOf(provider);
    const metric = quality.localMap.get(id)!;
    const values = new Map(Array.from(metric.values, ([residue, v]) => [residue, 1 - v]));
    quality.localMap.set(3, { ...metric, id: 3, values });
    const create = (metricId: number) => provider.factory({ structure }, { metricId });
    const at = StructureElement.Location.create(structure, structure.units[0], 0 as ElementIndex);
    expect(color(create(id), at)).not.toBe(color(create(3), at));
    // one of the other kind is not the theme's
    expect(color(create(id === 1 ? 2 : 1), at)).toBe(color(create(id), at));

    const before = create(id);
    expect(ColorTheme.areEqual(before, create(id))).toBe(true);
    // the same file read again: another model, of its own scores
    const other = await getStructure('pLDDT in [0,1]', 100);
    expect(ColorTheme.areEqual(before, provider.factory({ structure: other }, { metricId: id }))).toBe(false);
  });
});

describe('the models of a file, pLDDT and QMEAN', () => {
  const Others = [40, 95, 80, 60];
  /** Two models of one topology, each of its own scores, the ids of the second's atoms going on or starting again. */
  function twoModels(firstId: number) {
    const one = cif('pLDDT in [0,1]', 100);
    const atoms = one.split('\n').filter((l) => l.startsWith('ATOM '));
    const second = atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${firstId + i}`).replace(/1$/, '2'));
    const last = atoms[atoms.length - 1];
    return `${one.replace(last, [last, ...second].join('\n'))}${localRows(9, 2, Others, 100).join('\n')}\n`;
  }
  const scores = (model: Model) => {
    const unit = Structure.ofModel(model).units[0];
    return [0, 1, 2, 3].map((i) => plddtAt(StructureElement.Location.create(undefined, unit, unit.elements[i])));
  };
  const providers: ColorTheme.Provider<any, any>[] = [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider];
  const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
  async function themeOf(provider: ColorTheme.Provider<any, any>, structure: Structure) {
    const props = { metricId: metricOf(provider) };
    await provider.ensureCustomProperties!.attach(context, { structure }, props);
    return provider.factory({ structure }, props) as ColorTheme<any>;
  }
  const colors = (theme: ColorTheme<any>, structure: Structure, unit = 0) =>
    [0, 1, 2, 3].map((i) => {
      const u = structure.units[unit];
      return theme.color(StructureElement.Location.create(structure, u, u.elements[i]), false);
    });

  it.each([6, 1])('each by its own scores, the ids of the second from %i', async (firstId) => {
    const trajectory = await getTrajectory(twoModels(firstId));
    const [a, b] = [0, 1].map((i) => trajectory.getFrameAtIndex(i) as Model);
    expect([scores(a), scores(b)]).toEqual([Scores, Others]);
    for (const provider of providers) {
      const [one, two] = [a, b].map((m) => Structure.ofModel(m));
      const ofOne = colors(await themeOf(provider, one), one);
      const ofTwo = colors(await themeOf(provider, two), two);
      // the second's scores are the first's, a residue on
      expect(ofTwo).toEqual([ofOne[3], ofOne[0], ofOne[1], ofOne[2]]);
      // both at once
      const both = await Structure.ofTrajectory(trajectory, SyncRuntimeContext);
      const theme = await themeOf(provider, both);
      expect([colors(theme, both, 0), colors(theme, both, 1)]).toEqual([ofOne, ofTwo]);
    }
  });

  it.each([6, 1])('the frames that move the second: by its scores, one theme; its ids from %i', async (firstId) => {
    const model = (await getTrajectory(twoModels(firstId))).getFrameAtIndex(1) as Model;
    const frames = framesOf(model);
    // their numbers are the frames', one of them the file's other model's
    expect(frames.map((m) => m.modelNum)).toEqual([0, 1, 2]);
    expect(frames.map(scores)).toEqual([Others, Others, Others]);
    // read for a frame first
    expect(scores(model)).toEqual(Others);
    const structures = [model, ...frames].map((m) => Structure.ofModel(m));
    for (const provider of providers) {
      const themes: ColorTheme<any>[] = [];
      for (const s of structures) themes.push(await themeOf(provider, s));
      const expected = colors(themes[0], structures[0]);
      expect(new Set(expected).size).toBe(4);
      expect(themes.map((t, i) => colors(t, structures[i]))).toEqual(themes.map(() => expected));
      // nothing is colored again as it plays
      expect(themes.map((t) => ColorTheme.areEqual(themes[0], t))).toEqual([true, true, true, true]);
    }
  });

  it('the frames that move the second: its errors of pairs of residues', async () => {
    const fields = ['label_asym_id_1', 'label_seq_id_1', 'label_comp_id_1', 'label_asym_id_2', 'label_seq_id_2'];
    const text = `${twoModels(6).replace(/^2 QMEANDisCo .*$/m, '$&\n3 PAE PAE local-pairwise')}loop_
${['ordinal_id', 'model_id', ...fields, 'label_comp_id_2', 'metric_id', 'metric_value']
  .map((f) => `_ma_qa_metric_local_pairwise.${f}`)
  .join('\n')}
1 1 A 1 ALA A 2 ALA 3 1.5
2 2 A 1 ALA A 2 ALA 3 7.5
`;
    const model = (await getTrajectory(text)).getFrameAtIndex(1) as Model;
    const { frame } = (model.sourceData as MmcifFormat).data;
    const values = framesOf(model).map((m) => QualityAssessment.pairwiseMetricFromModelArchiveCIF(m, frame, 3)?.values);
    expect(values).toEqual([1, 2, 3].map(() => ({ 0: { 1: 7.5 } })));
  });

  it('the themes apply where any model has scores', async () => {
    const [[scored], [none]] = [
      [(await getTrajectory(twoModels(6))).representative],
      [(await getTrajectory(hemeCif())).representative],
    ];
    for (const provider of providers) {
      const applies = async (...models: Model[]) =>
        provider.isApplicable({ structure: await structureOfModels(...models) });
      expect([await applies(scored, none), await applies(none, scored), await applies(none)]).toEqual([
        true,
        true,
        false,
      ]);
    }
  });
});

describe('the models of a file, before any is attached', () => {
  it('each has its metrics to choose from, and its scores in a query', async () => {
    const trajectory = await getTrajectory(cif('pLDDT in [0,1]', 100));
    const [structure, none] = [Structure.ofModel(trajectory.representative), await getStructure('', 0, hemeCif())];
    const { metricId } = PLDDTConfidenceColorThemeProvider.getParams({ structure });
    expect(metricId).toMatchObject({ defaultValue: 1, options: [[1, 'pLDDT (pLDDT in [0,1])']] });
    expect(PLDDTConfidenceColorThemeProvider.getParams({ structure: none }).metricId.isHidden).toBe(true);

    const element = StructureElement.Location.create(structure, structure.units[0], 1 as ElementIndex);
    const { pLDDT, qmean } = QualityAssessment.symbols;
    const ask = (symbol: typeof pLDDT) => (symbol.fn as Function)({ element });
    expect([ask(pLDDT), ask(qmean)]).toEqual([0.8, 0.79]);
  });

  it('a file with a column of integrative models and no list of them: by the number of the model', async () => {
    const text = cif('pLDDT in [0,1]', 100)
      .replace('_atom_site.pdbx_PDB_model_num', '_atom_site.pdbx_PDB_model_num\n_atom_site.ihm_model_id')
      .replace(/^ATOM .*$/gm, '$& ?');
    const model = (await getTrajectory(text)).representative;
    expect([...QualityAssessment.fromModel(model).pLDDT!.values()]).toEqual(Scores.map((s) => s / 100));
  });
});

describe('the metric chosen', () => {
  it('of the theme’s kind: it is taken; of another or none, or not there: the first of the theme’s', () => {
    const metric = (id: number, kind?: 'pLDDT' | 'qmean') => ({ id, kind }) as QualityAssessment.Local;
    const [pLDDT, qmean] = [metric(1, 'pLDDT'), metric(2, 'qmean')];
    const quality = {
      localMap: new Map([pLDDT, qmean, metric(3), metric(4, 'pLDDT')].map((m) => [m.id, m])),
      default: { pLDDT, qmean },
    } as QualityAssessment;
    const chosen = (kind: 'pLDDT' | 'qmean') =>
      [1, 2, 3, 4, 5, undefined].map((id) => QualityAssessment.getLocal(quality, kind, id)?.id);
    expect(chosen('pLDDT')).toEqual([1, 1, 1, 4, 1, 1]);
    expect(chosen('qmean')).toEqual([2, 2, 2, 2, 2, 2]);
    expect(QualityAssessment.getLocal(undefined, 'pLDDT', 1)).toBeUndefined();
  });

  it('of a structure without atoms (a component another model has nothing of): nothing to choose from', () => {
    const structure = Structure.Empty;
    for (const provider of [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider])
      expect(() => provider.factory({ structure }, { metricId: 1 } as never)).not.toThrow();
  });
});

describe('a structure of two files', () => {
  const Type = 'pLDDT in [0,1]';
  /** The first's ids are of metrics of no kind here, one value each. */
  const ofNoKind = () => {
    const contacts = [Ids.pLDDT, Ids.qmean].map((id) => `${id} Contacts${id} 'contact probability' local\n`).join('');
    const rows = [Ids.pLDDT, Ids.qmean].flatMap((id, m) =>
      Scores.map((_, i) => `${100 + m * 4 + i} 1 A ${i + 1} ALA ${id} 0.3\n`),
    );
    return cif(Type, 100, { pLDDT: 3, qmean: 4 }).replace('3 pLDDT ', `${contacts}3 pLDDT `) + rows.join('');
  };
  it.each([
    ['the two the other way round', () => cif(Type, 100, { pLDDT: 2, qmean: 1 })],
    ['metrics of no kind before', ofNoKind],
  ])('by the metric of the theme’s kind, where they number them otherwise: %s', async (_, other) => {
    const [a, b] = await Promise.all(
      [cif(Type, 100), other()].map(async (t) => (await getTrajectory(t)).representative),
    );
    const structure = await structureOfModels(a, b);
    const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
    for (const provider of [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider]) {
      await provider.ensureCustomProperties!.attach(context, { structure });
      const props = PD.getDefaultValues(provider.getParams({ structure }));
      const theme = provider.factory({ structure }, props as never) as ColorTheme<any>;
      const [first, second] = structure.units.map((u) =>
        [0, 1, 2, 3].map((i) => theme.color(StructureElement.Location.create(structure, u, u.elements[i]), false)),
      );
      expect(first).toEqual(second);
      expect(new Set(first).size).toBe(4);
    }
  });
});

describe('QMEAN score colors', () => {
  it('each residue by its own score, in any order', async () => {
    const structure = await getStructure('pLDDT in [0,1]', 100);
    const color = (theme: ColorTheme<any>, i: number) =>
      theme.color(StructureElement.Location.create(structure, structure.units[0], i as ElementIndex), false);
    const create = () =>
      QmeanScoreColorThemeProvider.factory({ structure }, { metricId: Ids.qmean }) as ColorTheme<any>;
    const alone = [0, 1, 2, 3, 4].map((i) => color(create(), i));
    expect(new Set(alone).size).toBe(4);
    expect(alone[4]).toBe(alone[3]);

    const theme = create();
    const order = [0, 3, 4, 1, 4, 2, 0];
    expect(order.map((i) => color(theme, i))).toEqual(order.map((i) => alone[i]));
  });
});

describe('pLDDT confidence colors', () => {
  it('other B-factors, or other scores alone, are another theme', async () => {
    const structure = await getStructure('pLDDT', 1);
    const [model] = structure.models;
    const create = (m: Model) =>
      PLDDTConfidenceColorThemeProvider.factory({ structure: Structure.ofModel(m) }, { metricId: 1 });
    const { atomicConformation } = model;
    const bFactors = Column.ofFloatArray([1, 2, 3, 4, 5]);
    const otherB = { ...model, atomicConformation: { ...atomicConformation, B_iso_or_equiv: bFactors } };
    expect(ColorTheme.areEqual(create(model), create({ ...model }))).toBe(true);
    expect(ColorTheme.areEqual(create(model), create(otherB))).toBe(false);
    expect(ColorTheme.areEqual(create(model), create({ ...model, _staticPropertyData: {} }))).toBe(false);
    // of any model
    const [other] = (await getStructure('pLDDT', 1)).models;
    const otherOfB = { ...other, atomicConformation: { ...other.atomicConformation, B_iso_or_equiv: bFactors } };
    const both = async (second: Model) =>
      PLDDTConfidenceColorThemeProvider.factory({ structure: await structureOfModels(model, second) }, { metricId: 1 });
    expect(ColorTheme.areEqual(await both(other), await both({ ...other }))).toBe(true);
    expect(ColorTheme.areEqual(await both(other), await both(otherOfB))).toBe(false);
  });

  it('a residue without a score: each atom by its own B-factor', async () => {
    const structure = await getStructure('pLDDT', 1);
    QualityAssessmentProvider.get(structure.models[0]).value!.default!.pLDDT!.values.delete(3 as ResidueIndex);
    const byBfactor = [0, 75].map((b) => Color(plddtColor(b)));
    expect(byBfactor[0]).not.toBe(byBfactor[1]);
    expect(colorsOf(structure, 'params')).toEqual([...Expected.slice(0, 3), ...byBfactor]);
  });

  it('a pLDDT in 0–100 is colored by its band', async () => {
    const structure = await getStructure('pLDDT', 1);
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });

  it('a pLDDT in [0, 1] is colored by the band of the same score in 0–100', async () => {
    const structure = await getStructure('pLDDT in [0,1]', 100);
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });

  it('a pLDDT in another domain is normalized to 0–100', async () => {
    const structure = await getStructure('pLDDT', 10);
    QualityAssessmentProvider.get(structure.models[0]).value!.default!.pLDDT!.domain = [0, 10];
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });
});
