/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import { beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { withStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { ParticleSites, ParticleSiteTrace, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import { getPolymerTraceFrames } from '@molstar/model/props/computed/polymer-trace/frames';
import { createSiteColorValues, type SiteColorValues } from '@molstar/graphics/gl/renderable/site-color';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { ElementSymbolColors } from '@molstar/graphics/theme/color/element-symbol';
import { AminoAcidNames, ResidueHydrophobicity } from '@molstar/model/model/structure/model/types';
import { ResidueNameColorThemeProvider } from '@molstar/graphics/theme/color/residue-name';
import { SequenceIdColorThemeProvider } from '@molstar/graphics/theme/color/sequence-id';
import {
  attachColorLevels,
  ColorLevelsParams,
  type ColorLevelsProps,
  colorLevelPropsChanged,
  getColorLevelParts,
  getColorLevels,
  getColorLevelsDefines,
  setTargetColorLevels,
} from '../target/color-levels.js';
import { createTargetMember } from '../target/member.js';

type Level = ColorLevelsProps['colorLevels'][number];
type StructureTarget = Extract<ParticleTarget, { kind: 'structure' }>;

const level = (coloring: Level['coloring'], until: number, carbonColor: Level['carbonColor'] = 'next'): Level => ({
  coloring,
  until,
  carbonColor,
});
const props = (...colorLevels: Level[]): ColorLevelsProps => ({ colorLevels, colorLevelOverlap: 0.25 });
/** a theme of no list: no levels by it */
const noTheme = {} as ColorTheme<any>;
const noList = () => undefined;
const rgb = (color: Color) => Color.toRgb(color);

describe('levels of color', () => {
  const load = async (file: string, computed = false) => {
    const text = fs.readFileSync(new URL(`../../../../../../../data/examples/${file}`, import.meta.url));
    const cif = await CIF.parseText(text.toString()).run();
    if (cif.isError) throw new Error(cif.message);
    const block = cif.result.blocks[0];
    const { struct_conf, struct_sheet_range, ...categories } = block.categories;
    const trajectory = await trajectoryFromMmCIF(computed ? { ...block, categories } : block).run();
    return { kind: 'structure', structure: Structure.ofModel(trajectory.representative) } as StructureTarget;
  };
  let target: StructureTarget;
  beforeAll(async () => {
    target = await load('1cbs_updated.cif');
  });

  const sites = (trace?: ParticleSiteTrace) =>
    ({
      kind: 'sites',
      sites: ParticleSites.ofQuantized(
        3,
        {
          // the types 1, 0, 2
          data: Int16Array.of(0, 0, 0, 1, 4, 0, 0, 0, 0, 8, 0, 2),
          origin: Vec3(),
          scale: 0.5,
          typeRadii: Float32Array.of(1.7, 1.55, 1.8),
          typeElements: Uint8Array.of(6, 7, 0),
        },
        undefined,
        undefined,
        undefined,
        trace,
      ),
    }) as Extract<ParticleTarget, { kind: 'sites' }>;

  it('are none by default, near to far, those at no size left out, four at most', () => {
    expect(getColorLevels(PD.getDefaultValues(ColorLevelsParams))).toEqual([]);
    const far = level('residue-name', 2);
    const near = level('element', 0.5);
    expect(getColorLevels(props(far, level('hydrophobicity', 0), near))).toEqual([near, far]);
    expect(getColorLevels(props(...[5, 4, 3, 2, 1].map((u) => level('element', u)))).map((l) => l.until)).toEqual([
      1, 2, 3, 4,
    ]);
    expect(colorLevelPropsChanged(props(far), props(far))).toBe(false);
    expect(colorLevelPropsChanged(props(far), props({ ...far, until: 3 }))).toBe(true);
    // props of a type that has none
    expect(colorLevelPropsChanged({}, {})).toBe(false);
  });

  /** the texel of level `k` of group `g`, by its type */
  const texel = (v: SiteColorValues, g: number, k: number) => {
    const types = v.tSiteType.ref.value.array;
    const entry = types[g * 2] + 256 * types[g * 2 + 1];
    const o = (entry * v.dSiteColorLevels.ref.value + k) * 4;
    return Array.from(v.tSiteColor.ref.value.array.subarray(o, o + 4));
  };

  it("of a structure: an element's colors by its themes, near to far, a set of them once", () => {
    const { structure } = target;
    const { elementCount } = structure;
    const values = createSiteColorValues();
    const p = props(level('residue-name', 2), level('element', 0.5));
    expect(setTargetColorLevels(target, 'surface', p, values, false, elementCount, noTheme)).toBe(true);
    expect(values.dSiteColor.ref.value).toBe('groupType');
    expect(values.dSiteColorLevels.ref.value).toBe(2);
    expect(Array.from(values.uSiteColorEnds.ref.value)).toEqual([0.5, 2, 0, 0]);
    expect(values.uSiteColorRange.ref.value[0]).toBe(0.25);
    expect(values.tSiteType.ref.value.count).toBe(elementCount * 2);
    expect(values.tSiteColor.ref.value.count).toBeLessThan(200);
    const theme = ResidueNameColorThemeProvider.factory({ structure }, ResidueNameColorThemeProvider.defaultValues);
    const l = StructureElement.Location.create(structure);
    let g = 0;
    for (const unit of structure.units) {
      l.unit = unit;
      for (const element of unit.elements as ArrayLike<number> & Iterable<number>) {
        l.element = element;
        const symbol = unit.model.atomicHierarchy.atoms.type_symbol.value(element) as unknown as string;
        if (symbol === 'C') expect(texel(values, g, 0)[3]).toBe(0);
        else expect(texel(values, g, 0)).toEqual([...rgb((ElementSymbolColors as any)[symbol]), 255]);
        expect(texel(values, g, 1)).toEqual([...rgb((theme as any).color(l, false)), 255]);
        g += 1;
      }
    }
    // the first entry the groups' mean
    const sum = [0, 0, 0];
    for (let i = 0; i < elementCount; ++i) texel(values, i, 1).forEach((c, k) => k < 3 && (sum[k] += c));
    const means = Array.from(values.tSiteColor.ref.value.array.subarray(4, 8));
    expect(means).toEqual([...sum.map((c) => Math.round(c / elementCount)), 255]);
    // a surface whose count of groups is not known yet
    const unknown = createSiteColorValues();
    setTargetColorLevels(target, 'surface', p, unknown, false, 1, noTheme);
    expect(unknown.tSiteType.ref.value.array).toEqual(values.tSiteType.ref.value.array);
    // the same arrays for its other surfaces
    const other = createSiteColorValues();
    setTargetColorLevels(target, 'surface', p, other, false, elementCount, noTheme);
    expect(other.tSiteType.ref.value).toBe(values.tSiteType.ref.value);
    // more than a byte tells
    const by = createSiteColorValues();
    const many = props(level('sequence-id', 1), level('element', 2, 'element'));
    setTargetColorLevels(target, 'surface', many, by, false, elementCount, noTheme);
    expect(by.tSiteColor.ref.value.count / 2).toBeGreaterThan(256);
    const own = SequenceIdColorThemeProvider.factory({ structure }, SequenceIdColorThemeProvider.defaultValues);
    g = 0;
    for (const unit of structure.units) {
      l.unit = unit;
      for (const element of unit.elements as ArrayLike<number> & Iterable<number>) {
        l.element = element;
        expect(texel(by, g, 0)).toEqual([...rgb((own as any).color(l, false)), 255]);
        g += 1;
      }
    }
  });

  it('of a structure by secondary structure: computed for it before, nothing to wait for then', async () => {
    expect(attachColorLevels(RuntimeContext.Synchronous, target, props(level('element', 1)))).toBe(undefined);
    const p = props(level('secondary-structure', 1));
    const { elementCount } = target.structure;
    const values = createSiteColorValues();
    setTargetColorLevels(target, 'cartoon', p, values, false, elementCount, noTheme);
    const before = values.tSiteColor.ref.value;
    await attachColorLevels(RuntimeContext.Synchronous, target, p);
    expect(attachColorLevels(RuntimeContext.Synchronous, target, p)).toBe(undefined);
    setTargetColorLevels(target, 'cartoon', p, values, false, elementCount, noTheme);
    expect(values.tSiteColor.ref.value).not.toBe(before);
    const colors = new Set<string>();
    for (let g = 0; g < elementCount; ++g) colors.add(texel(values, g, 0).join());
    expect(colors.size).toBeGreaterThan(3);
    // a particle pack's trace by the same colors
    const { Kind } = ParticleSiteTrace;
    const kinds = Uint8Array.of(Kind.Helix, Kind.Sheet, Kind.Coarse);
    const trace = { count: 3, kinds } as unknown as ParticleSiteTrace;
    setTargetColorLevels(sites(trace), 'cartoon', p, values, false, 3, noTheme);
    for (const g of [0, 1]) expect(colors.has(texel(values, g, 0).join())).toBe(true);
    expect(texel(values, 2, 0)[3]).toBe(0);
    // each kind a color of its own
    const all = Object.values(Kind).filter((k) => k !== Kind.Coarse);
    const every = { count: all.length, kinds: Uint8Array.from(all) } as unknown as ParticleSiteTrace;
    setTargetColorLevels(sites(every), 'cartoon', p, values, false, all.length, noTheme);
    expect(new Set(all.map((_, g) => texel(values, g, 0).join())).size).toBe(all.length);
  });

  it.each([
    // the file's types; computed, the file's left out (turns and bends too); nucleic
    ['1cbs_updated.cif', false, 3],
    ['1cbs_updated.cif', true, 5],
    ['1bna_confal_pyramids.cif', false, 1],
  ])(
    "of a structure's sites and trace by secondary structure: as the structure's, %s, computed %s",
    async (file, computed, told) => {
      const p = props(level('secondary-structure', 1));
      const of = await load(file, computed);
      const { structure } = of;
      await attachColorLevels(RuntimeContext.Synchronous, of, p);
      const own = createSiteColorValues();
      setTargetColorLevels(of, 'surface', p, own, false, structure.elementCount, noTheme);
      const count = structure.elementCount;
      const positions = new Float32Array(count * 3);
      /** by polymer element, its group in the structure */
      const points: number[] = [];
      let g = 0;
      for (const unit of structure.units) {
        const { elements, polymerElements, conformation } = unit;
        for (let i = 0; i < polymerElements.length; ++i) points.push(g + elements.indexOf(polymerElements[i]));
        for (let i = 0; i < elements.length; ++i, ++g) {
          positions[g * 3] = conformation.x(elements[i]);
          positions[g * 3 + 1] = conformation.y(elements[i]);
          positions[g * 3 + 2] = conformation.z(elements[i]);
        }
      }
      const plain: ParticleSites = { count, positions, radii: new Float32Array(count).fill(1.7) };
      const traced = await withStructureSiteTrace(RuntimeContext.Synchronous, plain, structure);
      // its shapes the structure's cartoon's, whatever is told apart
      const frames = structure.units.flatMap((u) =>
        u.polymerElements.length ? Array.from(getPolymerTraceFrames(u, structure).kinds) : [],
      );
      expect(Array.from(ParticleSiteTrace.getShapes(traced.trace!))).toEqual(frames);
      const pack = { kind: 'sites', sites: traced } as Extract<ParticleTarget, { kind: 'sites' }>;
      const cartoon = createSiteColorValues();
      setTargetColorLevels(pack, 'cartoon', p, cartoon, false, points.length, noTheme);
      expect(points.map((_, i) => texel(cartoon, i, 0))).toEqual(points.map((k) => texel(own, k, 0)));
      expect(new Set(points.map((_, i) => texel(cartoon, i, 0).join())).size).toBeGreaterThanOrEqual(told);
      const surface = createSiteColorValues();
      setTargetColorLevels(pack, 'surface', p, surface, false, count, noTheme);
      for (let i = 0; i < count; ++i) {
        if (ParticleSites.getKind(traced, i) !== undefined) expect(texel(surface, i, 0)).toEqual(texel(own, i, 0));
      }
    },
  );

  it("of sites: by their types, the spheres drawn from them, or a group's type", () => {
    const p = props(level('element', 1), level('residue-name', 2));
    const spheres = createSiteColorValues();
    setTargetColorLevels(sites(), 'spheres', p, spheres, true, 3, noTheme);
    expect(spheres.dSiteColor.ref.value).toBe('siteType');
    const n = [...rgb(ElementSymbolColors.N), 255];
    // carbon and no element: the next level's; no residues in sites: a level of none
    const table = [0, 0, 0, 0, 0, 0, 0, 0, ...n, ...new Array(12).fill(0)];
    expect(Array.from(spheres.tSiteColor.ref.value.array.subarray(0, 24))).toEqual(table);
    const surface = createSiteColorValues();
    setTargetColorLevels(sites(), 'surface', p, surface, false, 3, noTheme);
    // the groups' mean first: one of three by element, for what is drawn of no group; then as the spheres'
    const mean = [...n.slice(0, 3), 42, 0, 0, 0, 0];
    expect(Array.from(surface.tSiteColor.ref.value.array.subarray(0, 32))).toEqual([...mean, ...table]);
    expect(Array.from(surface.tSiteType.ref.value.array.subarray(0, 6))).toEqual([2, 0, 1, 0, 3, 0]);
  });

  it("of a pack's sites by their residues' secondary structure, as its trace's points", () => {
    const { Kind } = ParticleSiteTrace;
    const p = props(level('secondary-structure', 1));
    const trace = {
      count: 3,
      kinds: Uint8Array.of(Kind.Sheet, Kind.Helix, Kind.Coarse),
    } as unknown as ParticleSiteTrace;
    const cartoon = createSiteColorValues();
    setTargetColorLevels(sites(trace), 'cartoon', p, cartoon, false, 3, noTheme);
    const [sheet, helix] = [0, 1].map((g) => texel(cartoon, g, 0));
    // the sites of the types 1, 0 and 2: a helix, a sheet, not known
    const typeKinds = Uint8Array.of(Kind.Sheet + 1, Kind.Helix + 1, 0);
    const of: ParticleTarget = {
      kind: 'sites',
      sites: ParticleSites.ofQuantized(3, { ...sites().sites.quantized!, typeKinds }),
    };
    const spheres = createSiteColorValues();
    setTargetColorLevels(of, 'spheres', p, spheres, true, 3, noTheme);
    expect(Array.from(spheres.tSiteColor.ref.value.array.subarray(0, 12))).toEqual([...sheet, ...helix, 0, 0, 0, 0]);
    const surface = createSiteColorValues();
    setTargetColorLevels(of, 'surface', p, surface, false, 3, noTheme);
    expect([0, 1, 2].map((g) => texel(surface, g, 0))).toEqual([helix, sheet, [0, 0, 0, 0]]);
    // not quantized: a site its own
    const plain: ParticleTarget = {
      kind: 'sites',
      sites: {
        count: 2,
        positions: new Float32Array(6),
        radii: Float32Array.of(1, 1),
        kinds: Uint8Array.of(0, Kind.Helix + 1),
      },
    };
    const own = createSiteColorValues();
    setTargetColorLevels(plain, 'surface', p, own, false, 2, noTheme);
    expect([0, 1].map((g) => texel(own, g, 0))).toEqual([[0, 0, 0, 0], helix]);
    // told as the share it colors
    const parts = getColorLevelParts([plain], 'spacefill', p.colorLevels);
    expect(parts.map((x) => x.has[0]).sort()).toEqual([false, true]);
  });

  it('of spheres drawn from sites: an entry a type, as they look it up, whatever has colors and however many', () => {
    const none = createSiteColorValues();
    setTargetColorLevels(
      sites(),
      'spheres',
      props(level('secondary-structure', 1), level('sequence-id', 2)),
      none,
      true,
      3,
    );
    expect(none.tSiteColor.ref.value.count).toBe(3 * 2);
    expect(none.tSiteColor.ref.value.array.every((v) => v === 0)).toBe(true);
    // as many types as a site tells
    const count = 1 << 16;
    const typeElements = new Uint8Array(count);
    typeElements[count - 1] = 7;
    const { quantized } = sites().sites;
    const types = { ...quantized!, typeRadii: new Float32Array(count).fill(1), typeElements };
    const many = { kind: 'sites', sites: ParticleSites.ofQuantized(3, types) } as ParticleTarget;
    const values = createSiteColorValues();
    setTargetColorLevels(many, 'spheres', props(level('element', 1)), values, true, 3);
    expect(values.tSiteColor.ref.value.count).toBe(count);
    expect(Array.from(values.tSiteColor.ref.value.array.subarray((count - 1) * 4, count * 4))).toEqual([
      ...rgb(ElementSymbolColors.N),
      255,
    ]);
  });

  it('of a residue without a hydrophobicity none: the next level or its own', () => {
    const { sites: plain } = sites();
    const residues = { names: ['MSE', 'POPC', 'LEU'], indices: Uint16Array.of(0, 1, 2) };
    const pack = {
      kind: 'sites',
      sites: ParticleSites.ofQuantized(3, { ...plain.quantized!, typeResidues: residues }),
    } as ParticleTarget;
    const values = createSiteColorValues();
    setTargetColorLevels(pack, 'surface', props(level('hydrophobicity', 1)), values, false, 3, noTheme);
    // the sites' types: 1, 0, 2
    expect([0, 1, 2].map((g) => texel(values, g, 0)[3] > 0)).toEqual([false, true, true]);

    const { structure } = target;
    const own = createSiteColorValues();
    setTargetColorLevels(
      target,
      'surface',
      props(level('hydrophobicity', 1)),
      own,
      false,
      structure.elementCount,
      noTheme,
    );
    const { label_comp_id } = structure.model.atomicHierarchy.atoms;
    const { elements } = structure.units[0];
    const seen = new Set<boolean>();
    for (let g = 0; g < elements.length; ++g) {
      const name = label_comp_id.value(elements[g]);
      const has = name in ResidueHydrophobicity || AminoAcidNames.has(name);
      seen.add(has);
      expect(texel(own, g, 0)[3] > 0).toBe(has);
    }
    expect(seen.has(true)).toBe(true);
  });

  it("of a pack's sites and trace by their residues' names, as a structure's; those not known the next level's", () => {
    const names = ['', 'LEU', 'ASP'];
    const { sites: plain } = sites();
    const indices = Uint8Array.of(1, 2, 0);
    const residues = { names, indices: Uint16Array.from(indices) };
    const { Kind } = ParticleSiteTrace;
    const trace = { count: 3, kinds: Uint8Array.of(Kind.Helix, Kind.Sheet, Kind.Coil), residues };
    const create = () =>
      ({
        kind: 'sites',
        sites: ParticleSites.ofQuantized(
          3,
          { ...plain.quantized!, typeResidues: residues },
          undefined,
          undefined,
          undefined,
          trace as unknown as ParticleSiteTrace,
        ),
      }) as Extract<ParticleTarget, { kind: 'sites' }>;
    const { structure } = target;
    const p = props(level('hydrophobicity', 1), level('residue-name', 2));
    const own = createSiteColorValues();
    setTargetColorLevels(target, 'surface', p, own, false, structure.elementCount, noTheme);
    const l = StructureElement.Location.create(structure, structure.units[0]);
    const { label_comp_id } = structure.model.atomicHierarchy.atoms;
    const expected = (name: string) => {
      const g = structure.units[0].elements.findIndex((e) => label_comp_id.value(e) === name);
      l.element = structure.units[0].elements[g];
      return [texel(own, g, 0), texel(own, g, 1)];
    };
    expect(expected('LEU')).not.toEqual(expected('ASP'));
    const surface = createSiteColorValues();
    setTargetColorLevels(create(), 'surface', p, surface, false, 3, noTheme);
    // the sites' types: 1, 0, 2
    ['ASP', 'LEU'].forEach((name, g) => {
      expect([texel(surface, g, 0), texel(surface, g, 1)]).toEqual(expected(name));
    });
    expect(texel(surface, 2, 0)[3]).toBe(0);
    const cartoon = createSiteColorValues();
    const withKinds = props(...p.colorLevels, level('secondary-structure', 3));
    setTargetColorLevels(create(), 'cartoon', withKinds, cartoon, false, 3, noTheme);
    ['LEU', 'ASP'].forEach((name, g) => {
      expect([texel(cartoon, g, 0), texel(cartoon, g, 1)]).toEqual(expected(name));
    });
    expect(texel(cartoon, 2, 0)[3]).toBe(0);
    expect(new Set([0, 1, 2].map((g) => texel(cartoon, g, 2).join())).size).toBe(3);
    // spheres of a pack's targets: one table
    const [a, b] = [createSiteColorValues(), createSiteColorValues()];
    setTargetColorLevels(create(), 'spheres', p, a, true, 3, noTheme);
    setTargetColorLevels(create(), 'spheres', p, b, true, 5, noTheme);
    expect(a.tSiteColor.ref.value).toBe(b.tSiteColor.ref.value);
    expect(Array.from(a.tSiteColor.ref.value.array.subarray(0, 8))).toEqual(expected('LEU').flat());
  });

  it("are of one kind for every target of a list: what has no colors by them the next level's", () => {
    const p = props(level('residue-name', 2));
    const shape = { kind: 'shape', shape: {} } as unknown as ParticleTarget;
    for (const t of [target, sites(), shape]) {
      const values = createSiteColorValues();
      expect(setTargetColorLevels(t, 'surface', p, values, false, 3, noTheme)).toBe(true);
      expect([values.dSiteColor.ref.value, values.dSiteColorLevels.ref.value]).toEqual(['groupType', 1]);
      expect(values.tSiteType.ref.value.count).toBe(t === target ? target.structure.elementCount * 2 : 6);
      if (t !== target) expect(texel(values, 2, 0)).toEqual([0, 0, 0, 0]);
      expect(getColorLevelsDefines('surface', p, false, noList)).toEqual({
        dSiteColor: ['groupType'],
        dSiteColorLevels: [1],
        dSiteColorGroups: [1],
        dSiteColorList: ['off'],
        dTargetColorLevels: [0],
        dCopyColorLevels: [0],
      });
    }
    // a blob surface; no levels
    expect(setTargetColorLevels(target, undefined, p, createSiteColorValues(), false, 3, noTheme)).toBe(false);
    expect(getColorLevelsDefines(undefined, p, false, noList)).toBe(undefined);
    expect(getColorLevelsDefines('spheres', props(), true, noList)).toBe(undefined);
  });

  it('tells the parts of targets it colors as the values it makes do', () => {
    const p = props(level('element', 1), level('residue-name', 2), level('secondary-structure', 3));
    const { colorLevels } = p;
    const { quantized } = sites().sites;
    const { Kind } = ParticleSiteTrace;
    const trace = { count: 2, kinds: Uint8Array.of(Kind.Helix, Kind.Coarse) } as unknown as ParticleSiteTrace;
    const residues = { names: ['', 'ALA'], indices: Uint16Array.of(0, 1, 1) };
    const named = ParticleSites.ofQuantized(3, { ...quantized!, typeResidues: residues });
    const carbons = ParticleSites.ofQuantized(3, { ...quantized!, typeElements: Uint8Array.of(6, 6, 6) });
    const cases: [ParticleTarget, number][] = [
      [sites(), 3],
      [sites(trace), 3],
      [{ kind: 'sites', sites: named }, 3],
      [{ kind: 'sites', sites: carbons }, 3],
      [target, target.structure.elementCount],
      [{ kind: 'shape', shape: {} } as unknown as ParticleTarget, 1],
    ];
    const close = (v: number) => expect.closeTo(v, 1);
    for (const [t, count] of cases) {
      for (const type of ['spacefill', 'gaussian-surface', 'cartoon']) {
        const isCartoon = type === 'cartoon' && (t.kind === 'structure' || (t.kind === 'sites' && !!t.sites.trace));
        const kind = isCartoon ? 'cartoon' : type === 'gaussian-surface' ? 'surface' : 'spheres';
        const values = createSiteColorValues();
        setTargetColorLevels(t, kind, p, values, false, count, noTheme);
        let groups = Array.from({ length: isCartoon && t.kind === 'sites' ? 2 : count }, (_, i) => i);
        if (isCartoon && t.kind === 'structure') {
          groups = groups.filter((g) => {
            const { unitIndices, elementIndices } = t.structure.serialMapping;
            return (Array.from(t.structure.units[unitIndices[g]].polymerElements) as number[]).includes(
              elementIndices[g],
            );
          });
        }
        const drawn = [0, 1, 2].map((k) => groups.filter((g) => texel(values, g, k)[3] > 0).length / groups.length);
        const parts = getColorLevelParts([t], type, colorLevels);
        const told = [0, 1, 2].map((k) => parts.reduce((a, { has, weight }) => a + (has[k] ? weight : 0), 0));
        expect(told, `${t.kind} ${type}`).toEqual(drawn.map(close));
        expect(parts.reduce((a, { weight }) => a + weight, 0)).toBeCloseTo(1, 6);
      }
    }
    // all carbons: the next level's, or their own
    const ofCarbons = (c: Level['carbonColor']) =>
      getColorLevelParts([cases[3][0]], 'spacefill', [level('element', 1, c)]);
    expect(ofCarbons('next')).toEqual([{ has: [false], weight: expect.closeTo(1, 6) }]);
    expect(ofCarbons('element')).toEqual([{ has: [true], weight: expect.closeTo(1, 6) }]);
    // of its particle's own color: told apart from the next level's, half its groups' mean and more
    expect(ofCarbons('particle')).toEqual([{ has: [true], own: 0, weight: expect.closeTo(1, 6) }]);
    const meanOf = (t: ParticleTarget, c: Level['carbonColor']) => {
      const values = createSiteColorValues();
      setTargetColorLevels(t, 'surface', props(level('element', 1, c)), values, false, 3, noTheme);
      return values.tSiteColor.ref.value.array[3];
    };
    expect([meanOf(cases[3][0], 'next'), meanOf(cases[3][0], 'particle'), meanOf(cases[3][0], 'element')]).toEqual([
      0, 128, 255,
    ]);
    const two = { ...quantized!, typeElements: Uint8Array.of(6, 7, 6) };
    const mixed: ParticleTarget = { kind: 'sites', sites: ParticleSites.ofQuantized(3, two) };
    expect([meanOf(mixed, 'next'), meanOf(mixed, 'particle')]).toEqual([42, 128 + 42]);
    // a template's targets its own; none; of two targets each half
    const template = { kind: 'particles', particles: { targetMapping: new Map([[1, sites()]]) } } as never;
    const own = getColorLevelParts([sites()], 'spacefill', colorLevels);
    expect(getColorLevelParts([template], 'spacefill', colorLevels)).toEqual(own);
    expect(getColorLevelParts([], 'spacefill', colorLevels)).toEqual([{ has: [false, false, false], weight: 1 }]);
    const both = getColorLevelParts([cases[3][0], cases[5][0], sites()], 'spacefill', [level('element', 1)]);
    expect(both.find((b) => b.has[0])!.weight).toBeCloseTo(1 / 9, 6);
  });

  it("wait for nothing where nothing is to compute: a member's geometry made in the turn asked (its batch open)", () => {
    for (const p of [props(), props(level('element', 1), level('secondary-structure', 2))]) {
      let read = false;
      const { sites: own } = sites();
      const watched = {
        kind: 'sites',
        get sites() {
          read = true;
          return own;
        },
      } as unknown as ParticleTarget;
      const theme = { color: {}, size: { granularity: 'uniform', props: {}, size: () => 1 } };
      const ctx = { runtime: RuntimeContext.Synchronous };
      const targetProps = { type: 'spacefill', tryUseImpostor: true, ...p };
      const graphics = { capabilities: { fragDepth: true } };
      const made = createTargetMember(ctx as any, watched, theme as any, targetProps as any, graphics as any, -1);
      // its values, of the bare props and theme here, are not what is looked at
      made.catch(() => {});
      expect(read).toBe(true);
    }
  });
});
