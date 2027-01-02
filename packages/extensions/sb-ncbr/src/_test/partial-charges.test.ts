/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { type Model, Structure, StructureElement, type Unit } from '@molstar/model/model/structure';
import { framesOf, modelsOfCif, structureOfModels } from '@molstar/struct-plugin/testing';
import { sphereCif } from '@molstar/struct-plugin/testing-cifs';
import { ChargeColors, SbNcbrPartialChargesColorThemeProvider as Provider } from '../partial-charges/color.js';
import { SbNcbrPartialChargesLociLabelProvider } from '../partial-charges/labels.js';
import { SbNcbrPartialChargesPropertyProvider } from '../partial-charges/property.js';
import { ChargeLabel, residueChargeAt } from '../struct/charges.js';
import { chargesCif } from './struct-fixtures.js';

// The charges are by the ids of a file's atoms: each model, of one file or of several, has its own (the fixture's: two
// residues of three atoms and two; the charges of set 1, the one read).

const One = [-0.4, 0.1, 0.5, -0.3, 0.05];
const Two = [0.3, 0.3, 0.3, -0.2, -0.1];
/** The atoms' charges, or their residues' sums. */
const Sums = ([a, b, c, d, e]: number[]) => [a + b + c, a + b + c, a + b + c, d + e, d + e];
const Types = [
  ['atom', (charges: number[]) => charges],
  ['residue', Sums],
] as const;

/** The fixture with a second model, its atoms of ids 6 to 10, their charges given or none. */
function twoModelsCif(charges?: number[]) {
  const one = chargesCif();
  const atoms = one.split('\n').filter((l) => l.startsWith('ATOM '));
  const second = atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${i + 6}`).replace(/1$/, '2'));
  const last = atoms[atoms.length - 1];
  return [
    one.replace(last, [last, ...second].join('\n')).trimEnd(),
    ...(charges ?? []).map((c, i) => `1 ${i + 6} ${c}`),
    '',
  ].join('\n');
}

const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
async function themeOf(structure: Structure, chargeType: 'atom' | 'residue') {
  await Provider.ensureCustomProperties!.attach(context, { structure }, Provider.defaultValues);
  return Provider.factory({ structure }, { ...Provider.defaultValues, chargeType }) as ColorTheme<any>;
}
async function colorsOf(structure: Structure, chargeType: 'atom' | 'residue') {
  const theme = await themeOf(structure, chargeType);
  return structure.units.map((u) =>
    Array.from(u.elements, (e) => theme.color(StructureElement.Location.create(structure, u, e), false)),
  );
}

/** What charges are colored, over the largest of them all. */
function expected(...charges: number[][]) {
  const max = Math.max(...charges.flat().map(Math.abs));
  return charges.map((of) => of.map((c) => ChargeColors.getColor(c, max)));
}
const hex = (colors: number[][]) => colors.map((of) => of.map((c) => c.toString(16)));

/** The fixture with other charges, of the same atom ids. */
const otherCif = () => chargesCif().replace(/^1 (\d) -?[\d.]+$/gm, (_, id) => `1 ${id} ${Two[+id - 1]}`);

describe('SB NCBR partial charges, by model', () => {
  it.each(Types)('two files in one structure: each by its own charges, by %s', async (type, of) => {
    const [[a], [b]] = [await modelsOfCif(chargesCif()), await modelsOfCif(otherCif())];
    expect(hex(await colorsOf(await structureOfModels(a, b), type))).toEqual(hex(expected(of(One), of(Two))));
    // one without charges, first
    const [none] = await modelsOfCif(chargesCif().replaceAll('sb_ncbr_partial', 'not_read'));
    const missing = One.map(() => ChargeColors.MissingCharge);
    const [first, second] = await colorsOf(await structureOfModels(none, b), type);
    expect(hex([first, second])).toEqual(hex([missing, ...expected(of(Two))]));
  });

  it.each(Types)('two models of a file, the second read first, by %s', async (type, of) => {
    const [a, b] = await modelsOfCif(twoModelsCif(Two));
    const bothMax = type === 'atom' ? [One, Two] : undefined;
    const [second] = await colorsOf(Structure.ofModel(b), type);
    // the scale of the atoms is the file's, that of the residues the model's
    expect(second).toEqual(bothMax ? expected(...bothMax)[1] : expected(of(Two))[0]);
    expect(hex(await colorsOf(await structureOfModels(a, b), type))).toEqual(hex(expected(of(One), of(Two))));
  });

  it.each(Types)('a model the file has no charges of: none, and none of zero, by %s', async (type, of) => {
    const [a, b] = await modelsOfCif(twoModelsCif());
    const missing = One.map(() => ChargeColors.MissingCharge);
    expect(hex(await colorsOf(await structureOfModels(a, b), type))).toEqual(hex([...expected(of(One)), missing]));
  });

  it('the frames of a trajectory of coordinates: by the charges of the model they move, one theme', async () => {
    const [, model] = await modelsOfCif(twoModelsCif(Two));
    const structures = framesOf(model)
      .slice(0, 2)
      .map((m) => Structure.ofModel(m));
    await Provider.ensureCustomProperties!.attach(context, { structure: structures[0] }, Provider.defaultValues);
    // read once for the model, whichever frame is shown
    const values = structures.map((s) => SbNcbrPartialChargesPropertyProvider.get(s.model).value);
    expect(values[0]).toBeDefined();
    expect(values[1]).toBe(values[0]);
    const [first, second] = [await themeOf(structures[0], 'residue'), await themeOf(structures[1], 'residue')];
    expect(ColorTheme.areEqual(first, second)).toBe(true);
    for (const s of structures) expect(await colorsOf(s, 'residue')).toEqual(expected(Sums(Two)));
  });

  it('apply where any model has them', async () => {
    const [[a], [none]] = [await modelsOfCif(chargesCif()), await modelsOfCif(otherCif().replaceAll('sb_ncbr', 'not'))];
    const applies = async (...models: Model[]) =>
      Provider.isApplicable({ structure: await structureOfModels(...models) });
    expect([await applies(a, none), await applies(none, a), await applies(none)]).toEqual([true, true, false]);
  });

  it('another set read, or another file’s charges, is another theme', async () => {
    const [model] = await modelsOfCif(chargesCif());
    const structure = Structure.ofModel(model);
    const first = await themeOf(structure, 'atom');
    expect(ColorTheme.areEqual(first, await themeOf(structure, 'atom'))).toBe(true);
    const [other] = await modelsOfCif(chargesCif());
    expect(ColorTheme.areEqual(first, await themeOf(Structure.ofModel(other), 'atom'))).toBe(false);
    SbNcbrPartialChargesPropertyProvider.set(model, { typeId: 2 });
    expect(ColorTheme.areEqual(first, await themeOf(structure, 'atom'))).toBe(false);
  });

  it('the labels: the charge of the atom’s own model, none for a coarse element', async () => {
    const [a, b] = await modelsOfCif(twoModelsCif(Two));
    const [withSphere] = await modelsOfCif(`${chargesCif()}${sphereCif}`);
    const both = await structureOfModels(a, b);
    const mixed = Structure.ofModel(withSphere);
    await themeOf(both, 'atom');
    await themeOf(mixed, 'atom');
    const label = (structure: Structure, unit: number, granularity: string) => {
      const u = structure.units[unit];
      // Struct*'s line is of the residue for more than an atom
      const count = granularity === 'residue' ? 2 : 1;
      const indices = OrderedSet.ofBounds(0 as StructureElement.UnitIndex, count as StructureElement.UnitIndex);
      const loci = StructureElement.Loci(structure, [{ unit: u, indices }]);
      const ctx = { managers: { interactivity: { props: { granularity } } } } as unknown as PluginContext;
      const classic = SbNcbrPartialChargesLociLabelProvider(ctx).label(loci);
      const struct = ChargeLabel.line({} as never, { loci: () => loci } as never)?.text;
      return [classic, struct];
    };
    const strong = (text: string) => `<strong>${text}</strong>`;
    expect(label(both, 0, 'element')).toEqual([strong('Atom charge: -0.4000'), 'Atom charge: -0.4000']);
    expect(label(both, 1, 'element')).toEqual([strong('Atom charge: 0.3000'), 'Atom charge: 0.3000']);
    expect(label(both, 1, 'residue')).toEqual([strong('Residue charge: 0.9000'), 'Residue charge: 0.9000']);
    // of another file, the same atom ids
    const files = await structureOfModels(a, (await modelsOfCif(otherCif()))[0]);
    await themeOf(files, 'atom');
    expect(label(files, 1, 'element')).toEqual([strong('Atom charge: 0.3000'), 'Atom charge: 0.3000']);
    expect(label(mixed, 0, 'element')[1]).toBe('Atom charge: -0.4000');
    expect(label(mixed, 1, 'element')).toEqual([undefined, undefined]);
    // the sequence track's
    const first = (u: Unit) => StructureElement.Location.create(mixed, u, u.elements[0]);
    expect(mixed.units.map((u) => residueChargeAt(first(u))?.toFixed(1))).toEqual(['0.2', undefined]);
  });
});
