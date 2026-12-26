/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author sixty-66 <puzhexin@foxmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import {
  Queries,
  QueryContext,
  Structure,
  StructureElement,
  StructureProperties,
  StructureQuery,
  StructureSelection,
} from '@molstar/model/model/structure';

import type { WithinParams } from '../filters.js';

const examples = path.resolve(import.meta.dirname, '../../../../../../../../data/examples');

async function load1crn() {
  const parsed = await CIF.parse(fs.readFileSync(path.join(examples, '1crn.cif'), 'utf8')).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative);
}

describe('pick', () => {
  it('counts queries inside each current atom set', async () => {
    const structure = await load1crn();
    const ctx = new QueryContext(structure);
    const countResidues = Queries.atomset.countQuery(Queries.generators.residues());
    const groups = Queries.generators.atoms({
      groupBy: (ctx) => StructureProperties.residue.label_comp_id(ctx.element),
    });
    const selected = Queries.filters.pick(groups, (ctx) => countResidues(ctx) >= 5)(ctx);
    const names: string[] = [];
    StructureSelection.forEach(selected, (group) => {
      const unit = group.units[0];
      names.push(
        StructureProperties.residue.label_comp_id({ structure: group, unit, element: unit.elements[0] } as any),
      );
    });
    expect(names.sort()).toEqual(['ALA', 'CYS', 'ILE', 'PRO', 'THR']);
    expect(ctx.inputStructure).toBe(structure);
    expect(StructureSelection.structureCount(Queries.generators.residues()(ctx))).toBe(46);
    expect(countResidues(ctx)).toBe(46);
  });

  it('restores the input structure when an atom-set query throws', async () => {
    const structure = await load1crn();
    const ctx = new QueryContext(structure);
    const residues = StructureQuery.run(Queries.generators.residues(), structure);
    StructureSelection.forEach(residues, (residue, i) => {
      if (i === 0) ctx.currentStructure = residue;
    });
    const error = new Error('query failed');
    const count = Queries.atomset.countQuery((ctx) => {
      expect(ctx.inputStructure === ctx.currentStructure).toBe(true);
      throw error;
    });
    expect(() => count(ctx)).toThrow(error);
    expect(ctx.inputStructure).toBe(structure);
    expect(() => ctx.popInputStructure()).toThrow('Must push before pop.');
  });

  it('restores the current structure after a nested pick (perf-audit-2 05/B6)', async () => {
    const structure = await load1crn();
    const inner = Queries.filters.pick(Queries.generators.atoms(), () => true);
    // per residue: runs the inner pick, then reads its own residue
    const outer = Queries.filters.pick(Queries.generators.residues(), (ctx) => {
      const count = StructureSelection.structureCount(inner(ctx));
      return count > 0 && Queries.atomset.atomCount(ctx) >= 6;
    });
    const sel = StructureQuery.run(outer, structure);
    const residues = StructureSelection.structureCount(StructureQuery.run(Queries.generators.residues(), structure));
    const big = StructureSelection.structureCount(
      StructureQuery.run(
        Queries.filters.pick(Queries.generators.residues(), (ctx) => Queries.atomset.atomCount(ctx) >= 6),
        structure,
      ),
    );
    expect(big).toBeGreaterThan(0);
    expect(big).toBeLessThan(residues);
    expect(StructureSelection.structureCount(sel)).toBe(big);
  });

  it('restores the current structure after a nested withSameAtomProperties (perf-audit-2 05/B6)', async () => {
    const structure = await load1crn();
    const props = (ctx: QueryContext) => StructureProperties.residue.label_comp_id(ctx.element);
    const inner = Queries.filters.withSameAtomProperties(
      Queries.generators.residues(),
      Queries.generators.residues({ residueTest: (ctx) => props(ctx) === 'ALA' }),
      props,
    );
    // per residue: runs the inner filter, then reads its own residue
    const outer = Queries.filters.pick(Queries.generators.residues(), (ctx) => {
      StructureSelection.structureCount(inner(ctx));
      return Queries.atomset.atomCount(ctx) >= 6;
    });
    const big = Queries.filters.pick(Queries.generators.residues(), (ctx) => Queries.atomset.atomCount(ctx) >= 6);
    expect(StructureSelection.structureCount(StructureQuery.run(outer, structure))).toBe(
      StructureSelection.structureCount(StructureQuery.run(big, structure)),
    );
  });
});

describe('within', () => {
  const at = (name: string): StructureQuery =>
    Queries.generators.atoms({ atomTest: (ctx) => StructureProperties.atom.id(ctx.element) === +name });
  const each = Queries.generators.atoms({ groupBy: (ctx) => StructureProperties.atom.id(ctx.element) });
  const atoms = (structure: Structure) => {
    const out: { id: number; p: Vec3; r: number }[] = [];
    for (const unit of structure.units) {
      const l = StructureElement.Location.create(structure, unit);
      for (let i = 0; i < unit.elements.length; i++) {
        l.element = unit.elements[i];
        out.push({
          id: StructureProperties.atom.id(l),
          p: unit.conformation.position(l.element, Vec3()),
          r: StructureProperties.atom.vdw_radius(l),
        });
      }
    }
    return out;
  };
  const picked = (structure: Structure, params: Partial<WithinParams> & { maxRadius: number }, target = '100') =>
    atoms(
      StructureSelection.unionStructure(
        StructureQuery.run(Queries.filters.within({ query: each, target: at(target), ...params }), structure),
      ),
    )
      .map((a) => a.id)
      .sort((a, b) => a - b);

  it('measures from center to center, a radius added only where it is asked for', async () => {
    const structure = await load1crn();
    const all = atoms(structure);
    const t = all.find((a) => a.id === 100)!;
    const near = (test: (d: number, r: number) => boolean) =>
      all.filter((a) => test(Vec3.distance(a.p, t.p), a.r)).map((a) => a.id);

    expect(picked(structure, { maxRadius: 5 })).toEqual(near((d) => d <= 5));
    expect(picked(structure, { maxRadius: 5, minRadius: 0 })).toEqual(near((d) => d <= 5));
    expect(picked(structure, { maxRadius: 5, invert: true })).toEqual(near((d) => d > 5));
    const vdw = (ctx: QueryContext) => StructureProperties.atom.vdw_radius(ctx.element);
    const withRadii = near((d, r) => d - r - t.r <= 5);
    expect(picked(structure, { maxRadius: 5, elementRadius: vdw })).toEqual(withRadii);
    expect(withRadii.length).toBeGreaterThan(near((d) => d <= 5).length);
  });

  it('with radii and a least distance: each pair of atoms, whatever is grouped', async () => {
    const structure = await load1crn();
    const all = atoms(structure);
    const vdw = (ctx: QueryContext) => StructureProperties.atom.vdw_radius(ctx.element);
    const sulfurs = (ctx: QueryContext) => StructureProperties.atom.type_symbol(ctx.element) === 'S';
    const target = Queries.generators.atoms({ atomTest: sulfurs });
    const ids = new Set(
      atoms(StructureSelection.unionStructure(StructureQuery.run(target, structure))).map((a) => a.id),
    );
    const targets = all.filter((a) => ids.has(a.id));
    const distances = (a: { p: Vec3; r: number }, radii: boolean) =>
      targets.map((t) => Math.max(0, Vec3.distance(a.p, t.p) - (radii ? a.r + t.r : 0)));
    for (const radii of [true, false]) {
      const radius = radii ? { elementRadius: vdw } : {};
      const between = all.filter((a) => {
        const d = distances(a, radii);
        return !d.some((x) => x < 2) && d.some((x) => x < 6);
      });
      expect(between.length).toBeGreaterThan(0);
      expect(picked(structure, { target, minRadius: 2, maxRadius: 6, ...radius })).toEqual(between.map((a) => a.id));
      expect(picked(structure, { target, minRadius: 6, maxRadius: 2, ...radius })).toEqual([]);
    }
    const near = all.filter((a) => distances(a, true).some((x) => x <= 1));
    expect(picked(structure, { target, maxRadius: 1, elementRadius: vdw })).toEqual(near.map((a) => a.id));
    // whole residues: one atom is enough
    const residues = StructureQuery.run(
      Queries.filters.within({ query: Queries.generators.residues(), target, maxRadius: 1, elementRadius: vdw }),
      structure,
    );
    const nearIds = new Set(near.map((a) => a.id));
    let expected = 0;
    StructureSelection.forEach(StructureQuery.run(Queries.generators.residues(), structure), (r) => {
      if (atoms(r).some((a) => nearIds.has(a.id))) expected++;
    });
    expect(StructureSelection.structureCount(residues)).toBe(expected);
  });

  it('reads a radius once an atom, not once a pair', async () => {
    const structure = await load1crn();
    let reads = 0;
    const elementRadius = () => (reads++, 1);
    for (const minRadius of [0, 1]) {
      reads = 0;
      const all = Queries.generators.all;
      StructureQuery.run(
        Queries.filters.within({ query: each, target: all, minRadius, maxRadius: 2, elementRadius }),
        structure,
      );
      expect(reads).toBe(2 * structure.elementCount);
    }
  });

  it('nothing is within a distance of nothing', async () => {
    const structure = await load1crn();
    expect(picked(structure, { maxRadius: 5 }, '99999')).toEqual([]);
    expect(picked(structure, { maxRadius: 5, elementRadius: () => 1 }, '99999')).toEqual([]);
  });
});
