/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Iván Francés Alcántara <56117446+ifrancesalcantara@users.noreply.github.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Bond, Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import { SIFTSMapping } from '@molstar/model/props/sequence/sifts-mapping';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import { SIFTSMappingColorThemeProvider } from '../sifts-mapping.js';

// chains A and B map to two UniProt accessions, chain C (a second copy of A's protein) to A's, chain D to none
const Cif = `data_TEST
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
_atom_site.pdbx_sifts_xref_db_name
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
_atom_site.pdbx_sifts_xref_db_res
ATOM 1 C CA GLY A 1 1 0.0 0.0 0.0 1 A 1 UNP P69905 1 G
ATOM 2 C CA ALA A 1 2 3.8 0.0 0.0 2 A 1 UNP P69905 2 A
ATOM 3 C CA GLY B 2 1 0.0 5.0 0.0 1 B 1 UNP P68871 1 G
ATOM 4 C CA GLY C 1 1 0.0 10.0 0.0 1 C 1 UNP P69905 1 G
ATOM 5 C CA GLY D 3 1 0.0 15.0 0.0 1 D 1 ? ? ? ?
`;

// a sphere beside them, the first of its kind as the first atom is of its own
const Sphere = `loop_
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
1 1 1 2 E 20.0 0.0 0.0 3.0 1.0 1
`;

async function getStructure(cif = Cif) {
  const parsed = await CIF.parseText(cif).run();
  if (parsed.isError) {
    throw new Error(parsed.message);
  }

  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  const model = trajectory.representative;

  const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
  await SIFTSMapping.Provider.attach(context, model);

  return Structure.ofModel(model);
}

const DefaultProps = PD.getDefaultValues(SIFTSMappingColorThemeProvider.getParams({}));

function createTheme(structure: Structure, props = DefaultProps) {
  return SIFTSMappingColorThemeProvider.factory({ structure }, props);
}

/** The rows of the theme's legend, which must be a table legend. */
function getLegendTable(theme: ReturnType<typeof createTheme>) {
  const legend = theme.legend;
  if (legend?.kind !== 'table-legend') {
    throw new Error(`Expected a table legend, got ${legend?.kind}`);
  }

  return legend.table;
}

function getChainUnit(structure: Structure, asymId: string) {
  const chainAsymIds = structure.model.atomicHierarchy.chains.label_asym_id;

  return structure.units.find((unit) => {
    if (!Unit.isAtomic(unit)) return false;
    const chainIndex = unit.chainIndex[unit.elements[0]];
    return chainAsymIds.value(chainIndex) === asymId;
  })!;
}

function getChainColor(structure: Structure, theme: ReturnType<typeof createTheme>, asymId: string) {
  const unit = getChainUnit(structure, asymId);
  const firstAtom = StructureElement.Location.create(structure, unit, unit.elements[0]);

  return theme.color(firstAtom, false);
}

describe('SIFTS mapping color theme', () => {
  it('a coarse element is not mapped, nor its half of a bond', async () => {
    const structure = await getStructure(Cif + Sphere);
    const theme = createTheme(structure);
    const color = theme.color as LocationColor;
    const first = (isAtomic: boolean) => structure.units.find((u) => Unit.isAtomic(u) === isAtomic)!;
    const index = 0 as StructureElement.UnitIndex;

    const [atom, sphere] = [true, false].map((isAtomic) => {
      const unit = first(isAtomic);
      const bond = Bond.Location(structure, unit, index, structure, first(true), index);
      const colors = [
        color(StructureElement.Location.create(structure, unit, unit.elements[0]), false),
        color(bond, false),
      ];
      expect(colors[1]).toBe(colors[0]);
      return colors[0];
    });
    expect(atom).toBe(getChainColor(structure, theme, 'A'));
    expect(sphere).toBe(getChainColor(structure, theme, 'D'));
    expect(sphere).not.toBe(atom);

    const first0 = first(false);
    const at = StructureElement.Location.create(structure, first0, first0.elements[0]);
    expect([SIFTSMapping.getKey(at), SIFTSMapping.getLabel(at)]).toEqual(['', undefined]);
  });

  it('another mapping is another theme: what is drawn is colored again', async () => {
    const structure = await getStructure();
    expect(ColorTheme.areEqual(createTheme(structure), createTheme(structure))).toBe(true);
    expect(ColorTheme.areEqual(createTheme(structure), createTheme(await getStructure()))).toBe(false);
  });

  it('a chain of two accessions: each residue by its own, a half of a bond by its atom', async () => {
    const structure = await getStructure(Cif.replace('UNP P69905 2 A', 'UNP P68871 2 A'));
    const theme = createTheme(structure);
    const color = theme.color as LocationColor;
    const unit = getChainUnit(structure, 'A');
    const [a, b] = Array.from(unit.elements, (e) => color(StructureElement.Location.create(structure, unit, e), false));
    expect([a, b]).toEqual([getChainColor(structure, theme, 'C'), getChainColor(structure, theme, 'B')]);
    expect(a).not.toBe(b);

    const half = (i: number, j: number) =>
      Bond.Location(structure, unit, i as StructureElement.UnitIndex, structure, unit, j as StructureElement.UnitIndex);
    expect([color(half(0, 1), false), color(half(1, 0), false)]).toEqual([a, b]);
  });
});

describe('SIFTS mapping color theme legend', () => {
  it('lists each mapped accession once, with the color its residues get', async () => {
    const structure = await getStructure();
    const theme = createTheme(structure);

    expect(getLegendTable(theme)).toEqual([
      ['P69905', getChainColor(structure, theme, 'A')],
      ['P68871', getChainColor(structure, theme, 'B')],
    ]);

    // chain C is a second copy of chain A's protein
    expect(getChainColor(structure, theme, 'C')).toBe(getChainColor(structure, theme, 'A'));
  });

  it('lists only the accessions of the residues in the structure', async () => {
    const structure = await getStructure();
    const chainB = Structure.create([getChainUnit(structure, 'B')], { parent: structure });

    const theme = createTheme(chainB);

    const labels = getLegendTable(theme).map(([label]) => label);
    expect(labels).toEqual(['P68871']);
  });

  it('has no legend when no residue is mapped', async () => {
    const structure = await getStructure();
    const chainD = Structure.create([getChainUnit(structure, 'D')], { parent: structure });

    const theme = createTheme(chainD);

    expect(theme.legend).toBeUndefined();
  });

  it('puts accessions that share a palette color in one row', async () => {
    const structure = await getStructure();
    const red = Color(0xff0000);
    const oneColorPalette = { name: 'colors' as const, params: { list: { kind: 'set' as const, colors: [red] } } };

    const theme = createTheme(structure, { ...DefaultProps, palette: oneColorPalette });

    expect(getLegendTable(theme)).toEqual([['P69905, P68871', red]]);
  });
});
