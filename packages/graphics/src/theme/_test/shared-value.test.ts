/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { beforeAll, describe, expect, it, vi } from 'vitest';
import { Column } from '@molstar/core/data/db';
import { SortedArray } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { AtomPartialCharge } from '@molstar/model/formats/structure/property/partial-charge';
import { NullLocation } from '@molstar/model/model/location';
import { Bond, Structure, StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import { AccessibleSurfaceAreaProvider } from '@molstar/model/props/computed/accessible-surface-area';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { AccessibleSurfaceAreaColorThemeProvider } from '../../props/computed/themes/accessible-surface-area.js';
import type { ColorTheme } from '../color.js';
import { BuiltInColorThemes } from '../color/catalog.js';
import { byChain, byResidue } from '../shared-value.js';

// two chains each of atoms, spheres and gaussians, so that each kind has chains 0 and 1; residue 2 of chain A is of two
// names (microheterogeneity); entity 1 has two sources, entity 3 one
const Cif = `data_TEST
loop_
_entity.id
_entity.type
1 polymer
2 water
3 polymer
4 polymer
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
C 3
D 4
E 4
F 1
loop_
_entity_poly.entity_id
_entity_poly.type
1 'polypeptide(L)'
3 'polypeptide(L)'
4 'polypeptide(L)'
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
1 1 GLY n
1 2 ALA y
1 2 TRP y
1 3 LYS n
3 1 GLY n
3 2 PHE n
3 3 LYS n
3 4 ASP n
4 1 VAL n
4 2 ARG n
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_src_id
_entity_src_gen.pdbx_gene_src_scientific_name
_entity_src_gen.pdbx_beg_seq_num
_entity_src_gen.pdbx_end_seq_num
1 1 'Homo sapiens' 1 2
1 2 'Mus musculus' 3 3
3 1 'Homo sapiens' 1 4
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N N  . GLY A 1 1 0.0 0.0 0.0 1 A 1
ATOM   2 C CA . GLY A 1 1 1.4 0.0 0.0 1 A 1
ATOM   3 N N  A ALA A 1 2 3.0 0.5 0.0 2 A 1
ATOM   4 C CA A ALA A 1 2 4.2 0.9 0.0 2 A 1
ATOM   5 N N  B TRP A 1 2 3.1 0.5 0.0 2 A 1
ATOM   6 C CA B TRP A 1 2 4.3 0.9 0.0 2 A 1
ATOM   7 C CA . LYS A 1 3 7.9 0.9 0.0 3 A 1
HETATM 8 O O  . HOH B 2 . 9.0 5.0 0.0 4 A 1
HETATM 9 O O  . HOH B 2 . 9.0 9.0 0.0 5 A 1
loop_
_ihm_model_list.model_id
_ihm_model_list.model_name
_ihm_model_list.assembly_id
_ihm_model_list.protocol_id
_ihm_model_list.representation_id
1 . 1 1 1
loop_
_ihm_sphere_obj_site.id
_ihm_sphere_obj_site.entity_id
_ihm_sphere_obj_site.seq_id_begin
_ihm_sphere_obj_site.seq_id_end
_ihm_sphere_obj_site.asym_id
_ihm_sphere_obj_site.Cartn_x
_ihm_sphere_obj_site.Cartn_y
_ihm_sphere_obj_site.Cartn_z
_ihm_sphere_obj_site.object_radius
_ihm_sphere_obj_site.rmsf
_ihm_sphere_obj_site.model_id
1 3 1 1 C 20.0 0.0 0.0 3.0 1.0 1
2 3 2 4 C 25.0 0.0 0.0 4.0 2.0 1
3 4 1 1 D 30.0 0.0 0.0 3.0 3.0 1
4 4 2 2 D 35.0 0.0 0.0 3.0 4.0 1
loop_
_ihm_gaussian_obj_site.id
_ihm_gaussian_obj_site.entity_id
_ihm_gaussian_obj_site.seq_id_begin
_ihm_gaussian_obj_site.seq_id_end
_ihm_gaussian_obj_site.asym_id
_ihm_gaussian_obj_site.mean_Cartn_x
_ihm_gaussian_obj_site.mean_Cartn_y
_ihm_gaussian_obj_site.mean_Cartn_z
_ihm_gaussian_obj_site.weight
_ihm_gaussian_obj_site.model_id
1 4 1 2 E 40.0 0.0 0.0 1.0 1
2 1 1 1 F 45.0 0.0 0.0 1.0 1
3 1 3 3 F 50.0 0.0 0.0 1.0 1
`;

// a second model, its chains at the indices of the first's: a unit of two chains of water, spheres of one asym id and two
// entities, gaussians of an entity without a sequence, two
// residues of one name that follow each other; an atom name and sources of its own
const Cif2 = `data_TEST2
loop_
_entity.id
_entity.type
1 polymer
2 water
3 polymer
4 polymer
loop_
_struct_asym.id
_struct_asym.entity_id
P 1
Q 2
R 2
S 1
T 4
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
1 1 ARG n
1 2 ARG n
1 3 ASP n
1 4 GLY n
1 5 PHE n
3 1 TRP n
3 2 LYS n
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_src_id
_entity_src_gen.pdbx_gene_src_scientific_name
_entity_src_gen.pdbx_beg_seq_num
_entity_src_gen.pdbx_end_seq_num
1 1 'Gallus gallus' 1 2
1 2 'Bos taurus' 3 5
3 1 'Gallus gallus' 1 2
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM   1 C CA ARG P 1 1 0.0 20.0 0.0 1 P 1
ATOM   2 C CB ARG P 1 1 1.4 20.0 0.0 1 P 1
ATOM   3 C CA ARG P 1 2 3.8 20.0 0.0 2 P 1
ATOM   4 C CA ASP P 1 3 7.6 20.0 0.0 3 P 1
HETATM 5 O O  HOH Q 2 . 9.0 25.0 0.0 4 P 1
HETATM 6 O O  HOH R 2 . 9.0 29.0 0.0 5 P 1
loop_
_ihm_model_list.model_id
_ihm_model_list.model_name
_ihm_model_list.assembly_id
_ihm_model_list.protocol_id
_ihm_model_list.representation_id
1 . 1 1 1
loop_
_ihm_sphere_obj_site.id
_ihm_sphere_obj_site.entity_id
_ihm_sphere_obj_site.seq_id_begin
_ihm_sphere_obj_site.seq_id_end
_ihm_sphere_obj_site.asym_id
_ihm_sphere_obj_site.Cartn_x
_ihm_sphere_obj_site.Cartn_y
_ihm_sphere_obj_site.Cartn_z
_ihm_sphere_obj_site.object_radius
_ihm_sphere_obj_site.rmsf
_ihm_sphere_obj_site.model_id
1 1 1 4 S 20.0 20.0 0.0 3.0 1.0 1
2 3 1 1 S 25.0 20.0 0.0 4.0 2.0 1
loop_
_ihm_gaussian_obj_site.id
_ihm_gaussian_obj_site.entity_id
_ihm_gaussian_obj_site.seq_id_begin
_ihm_gaussian_obj_site.seq_id_end
_ihm_gaussian_obj_site.asym_id
_ihm_gaussian_obj_site.mean_Cartn_x
_ihm_gaussian_obj_site.mean_Cartn_y
_ihm_gaussian_obj_site.mean_Cartn_z
_ihm_gaussian_obj_site.weight
_ihm_gaussian_obj_site.model_id
1 4 1 1 T 40.0 20.0 0.0 1.0 1
2 4 2 5 T 45.0 20.0 0.0 1.0 1
`;

/** the two models */
let structure: Structure;
/** every location of the structure */
let locations: StructureElement.Location[];
/** indices of `locations` in which each follows each, itself too: any value kept of the one before shows */
let inEveryOrder: number[];

async function structureOf(text: string) {
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative);
}

beforeAll(async () => {
  const units: Unit[] = [];
  for (const text of [Cif, Cif2]) {
    for (const u of (await structureOf(text)).units) {
      const id = units.length;
      units.push(Unit.create(id, id, id, u.traits, u.kind, u.model, u.conformation.operator, u.elements));
    }
  }
  structure = Structure.create(units);
  locations = structure.units.flatMap((unit) =>
    Array.from(unit.elements, (element) => StructureElement.Location.create(structure, unit, element)),
  );
  inEveryOrder = locations.flatMap((_, i) => locations.flatMap((_, j) => [i, j]));
});

const asymId = (l: StructureElement.Location) => StructureProperties.chain.label_asym_id(l);
/** the models number their entities alike, and are not of the same ones */
const entityId = (l: StructureElement.Location) =>
  `${structure.models.indexOf(l.unit.model)}|${StructureProperties.entity.id(l)}`;
const ofChain = (id: string) => locations.filter((l) => asymId(l) === id);

function createTheme(provider: ColorTheme.Provider<any, any>, props: object = {}, of = structure) {
  return provider.factory(
    { structure: of },
    { ...PD.getDefaultValues(provider.getParams({ structure: of })), ...props },
  ) as ColorTheme<any>;
}

/** the color of each `id`: one for all its locations */
function colorsBy(theme: ColorTheme<any>, id: (l: StructureElement.Location) => string) {
  const colors = new Map<string, number>();
  for (const i of inEveryOrder) {
    const l = locations[i];
    const color = theme.color(l, false);
    if ((colors.get(id(l)) ?? color) !== color) throw new Error(`two colors of ${id(l)}`);
    colors.set(id(l), color);
  }
  return colors;
}

describe('a value shared by the atoms of a chain or a residue', () => {
  it('the structure has what the themes must tell apart', () => {
    const chains = structure.units.map((u) => [
      u.kind,
      ...new Set(locations.filter((l) => l.unit === u).map((l) => `${asymId(l)}${StructureProperties.entity.id(l)}`)),
    ]);
    expect(chains).toEqual([
      [Unit.Kind.Atomic, 'A1'],
      [Unit.Kind.Atomic, 'B2'],
      [Unit.Kind.Spheres, 'C3'],
      [Unit.Kind.Spheres, 'D4'],
      [Unit.Kind.Gaussians, 'E4'],
      [Unit.Kind.Gaussians, 'F1'],
      [Unit.Kind.Atomic, 'P1'],
      [Unit.Kind.Atomic, 'Q2', 'R2'],
      [Unit.Kind.Spheres, 'S1', 'S3'],
      [Unit.Kind.Gaussians, 'T4'],
    ]);
  });

  it('byChain: made once a chain of atoms, for every coarse element', () => {
    const key = (l: StructureElement.Location) => `${asymId(l)}${entityId(l)}`;
    const get = vi.fn(key);
    const shared = byChain(get);
    for (const i of inEveryOrder) if (shared(locations[i]) !== key(locations[i])) throw new Error(`${i}`);

    get.mockClear();
    const atoms = inEveryOrder.map((i) => locations[i]).filter((l) => Unit.isAtomic(l.unit));
    atoms.forEach(byChain(get));
    // A, B, P, Q, R
    expect(get).toHaveBeenCalledTimes(5);
  });

  it('byResidue: made once for the atoms of a residue that follow each other, for every coarse element', () => {
    const key = (l: StructureElement.Location) =>
      `${asymId(l)}${Unit.isAtomic(l.unit) ? l.unit.residueIndex[l.element] : `|${l.element}`}`;
    const get = vi.fn(key);
    const shared = byResidue(get);
    for (const i of inEveryOrder) if (shared(locations[i]) !== key(locations[i])) throw new Error(`${i}`);

    get.mockClear();
    const atoms = locations.filter((l) => Unit.isAtomic(l.unit));
    atoms.forEach(byResidue(get));
    // three residues each of chains A and P, four waters, for fifteen atoms
    expect([atoms.length, get.mock.calls.length]).toEqual([15, 10]);
  });
});

describe('color themes of a structure of atoms and coarse elements', () => {
  it('chain-id, entity-id, polymer-id: a color an id', () => {
    const byAsymId = colorsBy(createTheme(BuiltInColorThemes['chain-id']), asymId);
    // the palette starts again with a model that is not numbered among others
    const chains = structure.models.map((m) => new Set(locations.filter((l) => l.unit.model === m).map(asymId)));
    expect(chains.map((ids) => [ids.size, new Set([...ids].map((id) => byAsymId.get(id))).size])).toEqual([
      [6, 6],
      [5, 5],
    ]);
    const byEntityId = colorsBy(createTheme(BuiltInColorThemes['entity-id']), entityId);
    expect([byEntityId.size, new Set(byEntityId.values()).size]).toEqual([8, 8]);

    const polymers = colorsBy(createTheme(BuiltInColorThemes['polymer-id']), asymId);
    const waters = ['B', 'Q', 'R'].map((id) => polymers.get(id));
    expect(new Set(waters).size).toBe(1);
    // eight polymers, and water
    expect([polymers.size, new Set(polymers.values()).size]).toEqual([11, 9]);
  });

  it('polymer-id: a chain of spheres of a polymer and another entity, whichever is first', async () => {
    const [polymer, water] = ['1 3 1 1 C 20.0', '2 3 2 4 C 25.0'];
    for (const [a, b] of [
      [polymer, water.replace('2 3', '2 2')],
      [polymer.replace('1 3', '1 2'), water],
    ]) {
      const s = await structureOf(Cif.replace(polymer, a).replace(water, b));
      const { color } = createTheme(BuiltInColorThemes['polymer-id'], {}, s);
      const spheres = s.units.find(Unit.isSpheres)!;
      const isWater = (e: number) => spheres.coarseElements.entity_id.value(e) === '2';
      const inChain = Array.from(spheres.elements).filter((e) => spheres.coarseElements.asym_id.value(e) === 'C');
      expect(inChain.map(isWater).sort()).toEqual([false, true]);
      const none = color(NullLocation, false);
      for (const e of inChain)
        expect(color(StructureElement.Location.create(s, spheres, e), false) === none).toBe(isWater(e));
    }
  });

  it('entity-id: the color of water alone is overridden', () => {
    const plain = colorsBy(createTheme(BuiltInColorThemes['entity-id']), entityId);
    const blue = colorsBy(
      createTheme(BuiltInColorThemes['entity-id'], { overrideWater: true, waterColor: 0x0000ff }),
      entityId,
    );
    expect(blue).toEqual(new Map(plain).set('0|2', 0x0000ff).set('1|2', 0x0000ff));
  });

  it('entity-source: none for water and an entity without one', () => {
    const theme = createTheme(BuiltInColorThemes['entity-source']);
    const sources = (id: string) => [...new Set(ofChain(id).map((l) => theme.color(l, false)))];
    // the two of entity 1, by atoms and by gaussians
    expect(sources('A').length).toBe(2);
    expect(sources('F')).toEqual(sources('A'));
    expect(sources('C').length).toBe(1);
    expect([sources('D'), sources('E'), sources('Q'), sources('T')]).toEqual(Array(4).fill(sources('B')));
  });

  it.each(['sequence-id', 'entity-source'] as const)('%s: a coarse element as the middle of its range', (name) => {
    const theme = createTheme(BuiltInColorThemes[name]);
    // residues 1 to 4 by a sphere, and 1 (twice), 2 and 3 by atoms
    const [sphere] = ofChain('S');
    const atoms = ofChain('P').map((l) => theme.color(l, false));
    expect(theme.color(sphere, false)).toBe(atoms[3]);
    expect(atoms.slice(0, 3)).not.toContain(atoms[3]);
  });

  it('atom-id: an element of no atom id has the default color', () => {
    const theme = createTheme(BuiltInColorThemes['atom-id']);
    const coarse = locations.filter((l) => !Unit.isAtomic(l.unit)).map((l) => theme.color(l, false));
    const atoms = locations.filter((l) => Unit.isAtomic(l.unit)).map((l) => theme.color(l, false));
    expect(new Set(coarse).size).toBe(1);
    // N, CA, O, and CB of the second model alone
    expect(new Set(atoms).size).toBe(4);
    expect(atoms).not.toContain(coarse[0]);
  });

  /** a theme's colors are those of one made for each location, and a bond's half that of its atom */
  function checkColors(provider: ColorTheme.Provider<any, any>) {
    const alone = locations.map((l) => createTheme(provider).color(l, false));
    const theme = createTheme(provider);
    expect(inEveryOrder.map((i) => theme.color(locations[i], false))).toEqual(inEveryOrder.map((i) => alone[i]));

    const index = (l: StructureElement.Location) =>
      SortedArray.indexOf(l.unit.elements, l.element) as StructureElement.UnitIndex;
    const halves: number[] = [];
    for (let k = 0; k < inEveryOrder.length; k += 2) {
      const [a, b] = [locations[inEveryOrder[k]], locations[inEveryOrder[k + 1]]];
      halves.push(theme.color(Bond.Location(structure, a.unit, index(a), structure, b.unit, index(b)), false));
    }
    expect(halves).toEqual(inEveryOrder.filter((_, k) => k % 2 === 0).map((i) => alone[i]));
    return alone;
  }

  const names = Object.keys(BuiltInColorThemes).filter((n) => !/^(particle|shape|volume)-/.test(n));
  it.each(names)('%s: what it keeps of other locations changes no color', (name) => {
    checkColors((BuiltInColorThemes as Record<string, ColorTheme.Provider<any, any>>)[name]);
  });

  it('partial-charge: a coarse element has none, not that of the atom of its index', () => {
    for (const model of structure.models) {
      const charges = Array.from({ length: model.atomicHierarchy.atoms._rowCount }, (_, i) => (i % 5) / 5);
      AtomPartialCharge.Provider.set(model, { data: Column.ofFloatArray(charges) });
    }
    const provider = BuiltInColorThemes['partial-charge'];
    const colors = checkColors(provider);
    const coarse = locations.map((l) => !Unit.isAtomic(l.unit));
    const noCharge = createTheme(provider).color(NullLocation, false);
    expect(colors.map((c) => c === noCharge)).toEqual(coarse);
  });

  it('accessible-surface-area: as above, water without an area between the residues', async () => {
    await AccessibleSurfaceAreaProvider.attach(
      { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() },
      structure,
    );
    const colors = checkColors(AccessibleSurfaceAreaColorThemeProvider);
    expect(new Set(colors).size).toBeGreaterThan(2);
    // two residues of one name next to each other, the first of two atoms
    const [first, , second] = ofChain('P');
    const [a, b] = [first, second].map((l) => colors[locations.indexOf(l)]);
    expect(a).not.toBe(b);
    const theme = createTheme(AccessibleSurfaceAreaColorThemeProvider);
    expect([first, second, first].map((l) => theme.color(l, false))).toEqual([a, b, a]);
  });
});
