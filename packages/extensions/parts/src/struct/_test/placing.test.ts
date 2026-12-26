/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @module-tag medium

import { Mat3, Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { placeOfStructure } from '@molstar/struct-plugin/extension';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import {
  background,
  color,
  definePart,
  focus,
  label,
  type Part,
  rotate,
  show,
  structure,
  superpose,
  transform,
  translate,
} from '../index.js';
import { matrixOf } from '../scene/placing.js';
import { documentOf } from '../scene/to-mvs.js';
import { Page, textCanvas } from './page.js';

textCanvas(beforeEach, afterEach);
const open = () => Page.open();
const Crn = 'https://files.test/crn.cif';
/** p53 as predicted, and its core domain as it was solved: the same protein, far apart in their files. */
const Af = 'AF-P04637-F1';
const cartoon = show('cartoon', 'polymer');

/** Where the page's document puts each structure, in its order: none, as loaded. */
const places = (p: Page) =>
  p
    .nodes('structure')
    .map((n) => n.children?.find((c) => c.kind === 'transform')?.params?.matrix as number[] | undefined);
const issues = async (p: Page, ...parts: Part[]) => (await p.show(...parts)).issues;
const shift = (m: readonly number[] | undefined) => m?.slice(12, 15).map((v) => Math.round(v));
const run = (p: Page, id: string, args: object) =>
  (p.plugin.commands.run as (id: string, args: object, options: object) => Promise<any>)(id, args, {
    origin: 'person',
  });

describe('one structure on another', () => {
  it('inside the one that moves, with what was found of it; beside, each on the first', async () => {
    const p = await open();
    let fit: { rmsd: number; paired: number } | undefined;
    const on = superpose('2ocj', (r) => {
      fit = r;
      return label(`RMSD ${r.rmsd.toFixed(1)}`, { residue: 100 });
    });
    await p.shown(structure('2ocj', cartoon), structure(Af, cartoon, on));
    expect(fit!.rmsd).toBeLessThan(2);
    expect(fit!.paired).toBeGreaterThan(150);
    expect(p.primitives('label')[0].text).toBe(`RMSD ${fit!.rmsd.toFixed(1)}`);
    const [first, second] = places(p);
    expect(first).toBeUndefined();
    expect(second).toHaveLength(16);
    // (where it says, it is)
    const [, moved] = p.structures;
    expect(Array.from(placeOfStructure(p.plugin, moved.id))).toEqual(second);
    await p.shown(structure('2ocj', cartoon), structure(Af, cartoon), superpose());
    expect(places(p)).toEqual([undefined, second]);
    await p.shown(superpose('2OCJ', { by: 'chains' }), structure(Af, cartoon), structure('2ocj', cartoon));
    expect(places(p)).toEqual([second, undefined]);
    // no longer said, it is back
    await p.shown(structure('2ocj', cartoon), structure(Af, cartoon));
    expect(places(p)).toEqual([undefined, undefined]);
  }, 60_000);

  it('by the fold, by atoms, by what of each; the same whatever a person has selected', async () => {
    const p = await open();
    const at = async (how: object) => {
      let r: any;
      await p.shown(
        structure('2ocj', cartoon),
        structure(
          Af,
          cartoon,
          superpose('2ocj', how, (x) => void (r = x)),
        ),
      );
      return { ...r, at: places(p)[1]! };
    };
    const chains = await at({ from: 'chain A and resi 94-289', to: 'chain A' });
    expect(chains.paired).toBeGreaterThan(150);
    const fold = await at({ by: 'tm-align' });
    expect(fold.tmScore).toBeGreaterThan(0);
    expect(fold.rmsd).toBeLessThan(3);
    const pairs = [120, 160, 200, 250].map((residue) => {
      const ca = { chain: 'A', residue, atom: 'CA' };
      return [ca, ca] as const;
    });
    expect(await at({ by: 'atoms', pairs })).toMatchObject({ paired: 4 });
    const was = (await at({})).at;
    await run(p, 'selection.set', { target: 'chain B' });
    await p.shown();
    expect((await at({})).at).toEqual(was);
  }, 60_000);

  it('goes with what it is on, then its own way; a chain of them in any order', async () => {
    const p = await open();
    const on = { entry: Af, ref: 'on' } as const;
    await p.shown(structure('2ocj', cartoon), structure(on, cartoon, superpose('2ocj')));
    const [, fits] = places(p);
    await p.shown(
      structure({ entry: Af, ref: 'last' }, cartoon, superpose('on'), translate([0, 5, 0])),
      structure(on, cartoon, superpose('2ocj')),
      structure('2ocj', cartoon, translate([40, 0, 0])),
    );
    const [last, second, first] = places(p).map((m) => m!.slice(12, 15));
    expect(first).toEqual([40, 0, 0]);
    expect(second[0]).toBeCloseTo(fits![12] + 40, 3);
    expect(last[0]).toBeCloseTo(second[0], 2);
    expect(last[1]).toBeCloseTo(second[1] + 5, 2);
  }, 60_000);

  it('what cannot be is said once, with the line; the others and the rest of its own stay', async () => {
    const p = await open();
    const cbs = structure('1cbs', cartoon);
    const one = async (...parts: Part[]) => {
      const all = await issues(p, ...parts);
      expect(all, JSON.stringify(all)).toHaveLength(1);
      return `${all[0].message}${all[0].hint ? ` | ${all[0].hint}` : ''}`;
    };
    expect(await one(cbs, superpose())).toMatch(/one structure.*structure\('1cbr', superpose\('1cbs'\)\)/);
    expect(await one(cbs, structure('2ocj', cartoon, superpose('9xyz')))).toMatch(
      /no structure '9xyz'.*'1cbs', '2ocj'/,
    );
    expect(await one(structure('1cbs', cartoon, superpose('1cbs')), structure('2ocj', cartoon))).toMatch(/on itself/);
    expect(await one(structure('1cbs', cartoon, superpose()), structure('2ocj', cartoon))).toMatch(
      /superpose\('2ocj'\)/,
    );
    const loop = [structure('1cbs', cartoon, superpose('2ocj')), structure('2ocj', cartoon, superpose('1cbs'))];
    expect(await one(...loop)).toMatch(/1cbs is on 2ocj is on 1cbs/);
    expect(places(p)).toEqual([undefined, undefined]);
    expect(p.picture).toHaveLength(2);
    expect(await one(cbs, structure('2ocj', cartoon, superpose('1cbs', { from: 'chain Q' })))).toMatch(
      /'chain Q' is not in 2OCJ/,
    );
    expect(await one(cbs, structure('2ocj', cartoon, superpose('1cbs', { by: 'ligands' })))).toMatch(/2OCJ|ligand/);
    const two = [
      [
        { residue: 100, atom: 'CA' },
        { residue: 10, atom: 'CA' },
      ],
    ] as const;
    expect(await one(cbs, structure('2ocj', cartoon, superpose('1cbs', { by: 'atoms', pairs: two })))).toMatch(
      /three or more/,
    );
    // (its own way is still gone)
    await p.show(cbs, structure('2ocj', cartoon, superpose('none'), translate([7, 0, 0])));
    expect(shift(places(p)[1])).toEqual([7, 0, 0]);
  }, 60_000);

  it('the first one not there: said once, the others where they were loaded', async () => {
    const p = await open();
    const all = await issues(p, structure('9xyz'), structure('1cbs', cartoon), structure('2ocj', cartoon), superpose());
    expect(all.filter((i) => i.message.startsWith('superpose'))).toHaveLength(1);
    expect(places(p).slice(1)).toEqual([undefined, undefined]);
    expect(p.picture).toHaveLength(2);
  }, 60_000);

  it('a function of the result: another superpose is left out, one that throws is said', async () => {
    const p = await open();
    const af = (then: () => Part) => [structure('2ocj', cartoon), structure(Af, cartoon, superpose('2ocj', then))];
    expect(await issues(p, ...af(() => [superpose('2ocj'), color('red')]))).toMatchObject([
      { code: 'struct.parts.no-superposition' },
    ]);
    expect(p.nodes('color').some((c) => c.params?.color === 'red')).toBe(true);
    const thrown = () => {
      throw new Error('no such luck');
    };
    expect(await issues(p, ...af(thrown))).toMatchObject([{ message: expect.stringContaining('no such luck') }]);
    expect(places(p)[1]).toBeDefined();
  }, 60_000);

  it('a part is no promise: one that is awaited is itself', async () => {
    const part = superpose('1cbs', () => null);
    expect(await part).toBe(part);
  });

  it('two entries over each other: a hint with the lines, none once one is placed', async () => {
    const p = await open();
    const [hint] = await issues(p, structure('1cbs', cartoon), structure(Af, cartoon));
    expect(hint).toMatchObject({ isHint: true, hint: expect.stringMatching(/superpose\(\).*translate\(/) });
    await p.shown(structure('1cbs', cartoon), structure(Af, cartoon, translate([90, 0, 0])));
    expect(await issues(p, structure('1cbs', cartoon), structure(Af, cartoon, translate([90, 0, 0])))).toEqual([]);
  }, 60_000);
});

describe('moved and turned', () => {
  const middle = Vec3.create(10, 20, 30);
  const at = (as: Parameters<typeof matrixOf>[0], v: [number, number, number]) =>
    Array.from(Vec3.transformMat4(Vec3(), Vec3.create(...v), matrixOf(as, middle) as Mat4)).map(
      (x) => Math.round(x * 1e6) / 1e6,
    );

  it('a turn is about its own middle; a rotation of MolViewSpec about the origin, unless it says a center', () => {
    expect(at({ axis: 'z', angle: 90 }, [10, 20, 30])).toEqual([10, 20, 30]);
    expect(at({ axis: 'z', angle: 90 }, [11, 20, 30])).toEqual([10, 21, 30]);
    expect(at({ axis: [0, 0, 7], angle: 90 }, [11, 20, 30])).toEqual([10, 21, 30]);
    const rotation = [0, 1, 0, -1, 0, 0, 0, 0, 1];
    expect(at({ rotation }, [1, 0, 0])).toEqual([0, 1, 0]);
    expect(at({ rotation, rotation_center: 'centroid' }, [11, 20, 30])).toEqual([10, 21, 30]);
    expect(at({ rotation, rotation_center: [1, 0, 0], translation: [0, 0, 5] }, [2, 0, 0])).toEqual([1, 1, 5]);
  });

  it.each([
    [{ by: [Number.NaN, 0, 0] }, /three numbers/],
    [{ axis: [0, 0, 0], angle: 90 }, /axis is none/],
    [{ axis: 'x', angle: Infinity }, /degrees/],
    [{ matrix: [1, 2] }, /16 numbers/],
    [{ matrix: [2, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1] }, /no turn/],
    [{ matrix: [1, 0, 0, 5, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1] }, /last row/],
    [{ rotation: [1, 0, 0, 0, 1, 0, 0, 0, -1] }, /mirror/],
    [{ translation: [1, 2] }, /three numbers/],
    [{ matrix: Array.from(Mat4.identity()), translation: [1, 0, 0] }, /leave the others out/],
    [{ rotation_center: 'middle' }, /'centroid'/],
  ] as const)('%j is refused: %s', (as, why) => {
    expect(matrixOf(as as never, middle)).toMatch(why);
  });

  it('a rounded rotation is one', () => {
    const r = Array.from(Mat3.fromRotation(Mat3(), 0.7, Vec3.create(0, 1, 0))).map((v) => Number(v.toFixed(3)));
    expect(typeof matrixOf({ rotation: r }, middle)).toBe('object');
  });

  it('in the order written; what is wrong is said by its line and the others hold', async () => {
    const p = await open();
    const crn = (...parts: Part[]) => structure(Crn, cartoon, ...parts);
    await p.shown(crn(rotate('z', 90), translate([10, 0, 0])));
    const [turned] = places(p);
    await p.shown(crn(translate([10, 0, 0]), rotate('z', 90)));
    // (about its own middle either way)
    places(p)[0]!.forEach((v, i) => expect(v).toBeCloseTo(turned![i], 4));
    expect(await issues(p, crn(rotate([0, 0, 0], 90), transform({ translation: [0, 3, 0] })))).toMatchObject([
      { code: 'struct.parts.bad-value', message: expect.stringMatching(/^rotate\(\[0, 0, 0\], 90\): the axis/) },
    ]);
    expect(shift(places(p)[0])).toEqual([0, 3, 0]);
    // the same said again writes nothing
    const { steps } = p;
    await p.show(crn(transform({ translation: [0, 3, 0] })));
    expect(p.steps).toBeLessThanOrEqual(steps + 1);
    expect(documentOf(p.plugin).lost.join()).not.toMatch(/transform/);
  }, 60_000);

  it('a person moves it from where the page put it: it stays theirs, undone to the page’s place', async () => {
    const p = await open();
    const at = (x: number, ...more: Part[]) => [structure(Crn, cartoon, translate([x, 0, 0]), ...more)];
    const now = () => shift(Array.from(placeOfStructure(p.plugin, p.structures[0].id)));
    await p.shown(...at(10));
    const ref = p.structures[0].id;
    const by = Mat4.fromTranslation(Mat4(), Vec3.create(10, 4, 0));
    expect((await run(p, 'structure.transform', { structure: ref, matrix: by })).ok).toBe(true);
    expect(now()).toEqual([10, 4, 0]);
    await p.shown(...at(10, color('red')));
    expect(now()).toEqual([10, 4, 0]);
    await p.shown(...at(20));
    expect(now()).toEqual([20, 4, 0]);
    const other = await open();
    await other.shown(...at(10));
    await run(other, 'structure.transform', { structure: other.structures[0].id, matrix: by });
    await other.plugin.commands.run('history.undo');
    expect(shift(Array.from(placeOfStructure(other.plugin, other.structures[0].id)))).toEqual([10, 0, 0]);
  }, 60_000);

  it('the crystal around it', async () => {
    const p = await open();
    await p.shown(structure({ url: Crn, type: 'symmetry_mates', radius: 6 }, cartoon));
    expect(p.nodes('structure')[0].params).toMatchObject({ type: 'symmetry_mates', radius: 6 });
    expect(p.plugin.models.scene.structureData(p.structures[0].id)!.units.length).toBeGreaterThan(1);
    expect(await issues(p, structure({ url: Crn, radius: 6 }))).toMatchObject([
      { message: expect.stringContaining("type: 'symmetry_mates'") },
    ]);
  }, 60_000);
});

describe('a part of one’s own', () => {
  const log: string[] = [];
  const surface = definePart<{ color: string }>({
    name: 'membrane',
    async make({ run, structure: s }, value) {
      log.push(`+${value.color} ${s.label}`);
      const r = await run('component.add', { structures: [s.ref], target: 'polymer', label: value.color });
      return r.ok ? r.value?.ref : undefined;
    },
  });
  const undone = definePart<string>({ name: 'told', make: (_, v) => () => void log.push(`-${v}`) });
  const told = () => log.splice(0);

  it('made once for its value and its structure, taken away with its line; a person’s removal stays', async () => {
    const p = await open();
    const crn = (...parts: Part[]) => structure(Crn, cartoon, ...parts);
    const labels = () => p.cells('structure-component').map((c) => c.obj?.label);
    await p.shown(crn(surface({ color: 'red' }), undone('a')));
    expect(told()).toHaveLength(1);
    const n = labels().length;
    await p.shown(crn(surface({ color: 'red' }), undone('a'), color('blue')), background('white'));
    expect(told()).toEqual([]);
    expect(labels()).toHaveLength(n);
    await p.shown(crn(surface({ color: 'blue' })));
    expect(told()).toEqual(['-a', expect.stringMatching(/^\+blue/)]);
    expect(labels()).toHaveLength(n);
    await p.shown(crn());
    expect(labels()).toHaveLength(n - 1);
    // another structure, another making
    await p.shown(crn(), structure('1cbs', cartoon), undone('b'));
    await p.shown(crn(), undone('b'));
    expect(told()).toEqual(['-b']);
    await p.shown();
    expect(told()).toEqual(['-b']);
  }, 60_000);

  it('what fails is its own fault: all it made is taken back, and what throws on its way out blocks nothing', async () => {
    const p = await open();
    const half = definePart({
      name: 'half',
      async make({ run, structure: s }) {
        await run('component.add', { structures: [s.ref], target: 'polymer', label: 'half' });
        throw new Error('no such luck');
      },
    });
    const stuck = definePart({
      name: 'stuck',
      make: () => () => {
        throw new Error('will not go');
      },
    });
    const crn = (...parts: Part[]) => structure(Crn, cartoon, ...parts);
    expect(await issues(p, crn(half(), stuck()))).toMatchObject([
      { message: expect.stringMatching(/^half.*no such luck/) },
    ]);
    expect(p.cells('structure-component').map((c) => c.obj?.label)).not.toContain('half');
    expect(await issues(p, crn(color('red'), undone('c')))).toMatchObject([
      { message: expect.stringMatching(/^stuck.*will not go/) },
    ]);
    expect(p.nodes('color').some((c) => c.params?.color === 'red')).toBe(true);
    expect(await issues(p, crn())).toEqual([]);
    expect(told()).toEqual(['-c']);
  }, 60_000);

  it('in a document as its toMVS says, else named as lost', async () => {
    const p = await open();
    const node = { kind: 'component', params: { selector: 'ligand' }, children: [] };
    const known = definePart<number>({ name: 'known', make: () => {}, toMVS: () => [node] });
    await p.shown(structure('1cbs', cartoon, known(1), undone('d')), focus('ligand'));
    const { data, lost } = documentOf(p.plugin);
    expect(JSON.stringify(data)).toContain(JSON.stringify(node));
    expect(lost.filter((l) => l.startsWith('told(…)'))).toHaveLength(1);
  }, 60_000);

  it.each([
    [() => definePart({ name: 'x' } as never), /make/],
    [() => definePart({ name: 'a b', make: () => {} }), /no name/],
    [() => superpose('1cbs', '1cbr' as never), /in the structure that moves/],
    [() => superpose(structure('1cbs') as never), /in the structure that moves/],
    [() => superpose('1cbs', { method: 'tm-align' } as never), /by: 'tm-align'/],
    [() => superpose('1cbs', { by: 'cealign' } as never), /tm-align/],
    [() => superpose('1cbs', { by: 'atoms' } as never), /pairs/],
    [() => translate(40 as never), /translate\(\[40, 0, 0\]\)/],
    [() => translate([4, 0]), /each of x, y and z/],
    [() => (rotate as (...a: unknown[]) => Part)(90, 'y'), /rotate\('y', 90\)/],
    [() => rotate([1, 1], 45), /three numbers/],
    [() => transform({ angle: 3 } as never), /no 'angle'/],
  ])('%s throws with the line', (f, why) => {
    expect(f).toThrow(why);
  });
});
