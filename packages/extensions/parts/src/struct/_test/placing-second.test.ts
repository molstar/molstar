/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @module-tag medium

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import {
  definePart,
  dihedral,
  label,
  type Part,
  rotate,
  show,
  spin,
  structure,
  superpose,
  type Superposed,
  transform,
  translate,
} from '../index.js';
import * as features from '@molstar/struct-plugin/default';
import { commandWords, NeedsToo } from '../scene/own.js';
import { documentOf } from '../scene/to-mvs.js';
import { Page, textCanvas } from './page.js';

// What a page's first tries met (`_spec` §9, §10): numbers rounded, chains of two kinds, a make that never ends.

textCanvas(beforeEach, afterEach);
const Crn = 'https://files.test/crn.cif';
const cartoon = show('cartoon', 'polymer');
const crn = (...parts: Part[]) => structure(Crn, cartoon, ...parts);
const labels = (p: Page) => p.cells('structure-component').map((c) => c.obj?.label);
const issues = async (p: Page, ...parts: Part[]) => (await p.show(...parts)).issues;
const command = (p: Page, id: string, args: object = {}) =>
  (p.plugin.commands.run as (id: string, args: object, options: object) => Promise<any>)(id, args, {
    origin: 'person',
  });

describe('where a structure lies', () => {
  it('a turn rounded to two decimals is that turn, and the structure is there', async () => {
    const p = await Page.open();
    const r = (v: number) => Math.round(v * 100) / 100;
    const [c, s] = [r(Math.cos(0.6)), r(Math.sin(0.6))];
    const rotation = [r(c * c), r(s * c), -s, -s, c, 0, r(c * s), r(s * s), c];
    await p.shown(crn(transform({ rotation, translation: [5, 0, 0] })));
    expect(p.structures).toHaveLength(1);
    const m = p.nodes('transform')[0].params!.matrix as number[];
    expect(Math.hypot(m[0], m[1], m[2])).toBeCloseTo(1, 10);
    expect(m[0] * m[4] + m[1] * m[5] + m[2] * m[6]).toBeCloseTo(0, 10);
    // what is none refuses itself, not the structure
    expect(await issues(p, crn(transform({ rotation: [1, 0, 0, 0, 1, 0, 0, 0, 2] })))).toHaveLength(1);
    expect(p.structures).toHaveLength(1);
  }, 60_000);

  it('1TUP on 2OCJ, whose first chain is DNA: protein on protein, with both numbers in words', async () => {
    const p = await Page.open();
    let fit!: Superposed;
    const on = (how: object) => superpose('2ocj', how, (r) => void (fit = r));
    await p.shown(
      structure('2ocj', cartoon),
      structure({ entry: '1tup', ref: 'b' }, cartoon, on({}), translate([50, 0, 0])),
    );
    expect(fit.chains).toEqual({ own: 'A', reference: 'A' });
    expect(fit.pruned!.rmsd).toBeLessThan(0.6);
    expect(fit.text).toMatch(/^RMSD 0\.\d\d Å over \d+/);
    expect(p.about(p.structures[1].id)).toBe(` 'b', on 2ocj (${fit.text}, chains), then moved [50, 0, 0]`);
    await p.shown(structure('2ocj', cartoon), structure({ entry: '1tup', ref: 'b' }, cartoon, on({ by: 'tm-align' })));
    expect(fit.tmScore).toBeGreaterThan(0.9);
    expect(fit.tmScoreOwn).toBeGreaterThan(0.9);
    const wrong = structure({ entry: '1tup', ref: 'b' }, cartoon, on({ from: 'chain E' }));
    const [issue] = await issues(p, structure('2ocj', cartoon), wrong);
    expect(issue.message).toContain('nucleic acid');
    expect(issue.hint).toBeUndefined();
  }, 60_000);

  it('a fit that says nothing is a hint; three pairs on a line are refused; which fit places it is asked', async () => {
    const p = await Page.open();
    const on = (how: object) => [structure('1cbs', cartoon), crn(superpose('1cbs', how))];
    const far = await p.show(...on({}));
    expect(far).toMatchObject({
      ok: true,
      issues: [{ isHint: true, message: expect.stringContaining('says little') }],
    });
    expect(await issues(p, ...on({ by: 'tm-align' }))).toMatchObject([
      { isHint: true, message: expect.stringContaining('TM-score') },
    ]);
    const pair = (n: number) => [
      { residue: n, atom: 'CA' },
      { residue: n, atom: 'CA' },
    ];
    expect(await issues(p, ...on({ by: 'atoms', pairs: [pair(10), pair(20), pair(10)] }))).toMatchObject([
      { message: expect.stringContaining('one line') },
    ]);
    const at = async (how: object) => {
      await p.shown(structure('2ocj', cartoon), structure('AF-P04637-F1', cartoon, superpose('2ocj', how)));
      return p.nodes('transform')[0].params!.matrix;
    };
    const pruned = await at({});
    expect(await at({ fit: 'pruned' })).toEqual(pruned);
    expect(await at({ fit: 'all' })).not.toEqual(pruned);
    expect(() => superpose('1cbs', { fit: 'best' } as never)).toThrow("'pruned'");
  }, 60_000);

  it('says what is wrong by the names the page has', async () => {
    const p = await Page.open();
    const twin = (ref: string, ...parts: Part[]) => structure({ entry: '1cbs', ref }, cartoon, ...parts);
    const [loop] = await issues(p, twin('a'), twin('b', superpose('c')), twin('c', superpose('b')));
    expect(loop.message).toMatch(/: (b is on c is on b|c is on b is on c), so none/);
    const [two] = await issues(p, twin('a'), twin('b'), crn(superpose('1cbs')));
    expect(two).toMatchObject({
      message: expect.stringContaining('2 structures'),
      hint: expect.stringContaining("'a', 'b'"),
    });
    const [ligands] = await issues(
      p,
      structure({ entry: '1cbs', ref: 'a' }),
      structure({ entry: '1tup', ref: 't' }, superpose('a', { by: 'ligands', from: 'ion' })),
    );
    expect(ligands).toMatchObject({
      message: expect.stringMatching(/has \d there, ZN/),
      hint: expect.stringContaining('from: { chain: '),
    });
    const cells = { url: Crn, type: 'symmetry', ijk_min: [1, 0, 0], ijk_max: [0, 0, 0] } as const;
    expect(await issues(p, structure(cells))).toMatchObject([{ message: expect.stringContaining('is above ijk_max') }]);
    expect(await issues(p, structure({ entry: 'AF-P04637-F1', type: 'symmetry_mates' }))).toMatchObject([
      { message: expect.stringContaining('no crystal') },
    ]);
    expect(p.structures).toHaveLength(1);
  }, 60_000);
});

describe('a dihedral, a spin, where a label lies', () => {
  it('the torsion of four atoms, by its sign; three on a line are none', async () => {
    const p = await Page.open();
    const at = (residue: number, atom: string) => ({ residue, atom });
    // phi in crambin's first helix
    await p.shown(crn(dihedral(at(10, 'C'), at(11, 'N'), at(11, 'CA'), at(11, 'C'))));
    const text = p.primitives('label')[0].text as string;
    expect(text).toMatch(/^−(5|6|7)\d°$/);
    expect(p.primitives('tube')).toHaveLength(3);
    // said as what it is, for a reader of the document
    expect(JSON.stringify(p.document)).toContain('"molstar_measurement":{"kind":"dihedral","points":[');
    expect(await issues(p, crn(dihedral(at(10, 'C'), at(11, 'N'), at(10, 'C'), at(11, 'C'))))).toMatchObject([
      { message: expect.stringMatching(/^dihedral\(.*same atom/) },
    ]);
    expect(() => dihedral('chain A', 'chain B', 'chain C')).toThrow('between 4 atoms');
  }, 60_000);

  it('a spin is the page’s until it is no longer said; still for who wants no motion', async () => {
    const p = await Page.open();
    const now = () => (p.plugin.models.settings.device.value as unknown as { animate: { name: string } }).animate;
    await p.shown(crn(), spin());
    expect(now()).toMatchObject({ name: 'spin', params: { speed: 0.05 } });
    expect(documentOf(p.plugin).lost).toContain('The spin: a document stands still');
    // a person's own stop stays while the page says the same
    await command(p, 'settings.set', { area: 'device', values: { animate: { name: 'off', params: {} } } });
    await p.shown(crn(), spin());
    expect(now().name).toBe('off');
    await p.shown(crn(), spin({ speed: -0.1 }));
    expect(now()).toMatchObject({ params: { speed: -0.1 } });
    await p.shown(crn());
    expect(now().name).toBe('off');
    const still = await Page.open({ settings: { overrides: { device: { reducedMotion: true } } } } as never);
    await still.shown(crn(), spin());
    expect((still.plugin.models.settings.device.value as unknown as { animate: { name: string } }).animate.name).toBe(
      'off',
    );
    expect(() => spin(0.1 as never)).toThrow('spin({ speed: 0.1 })');
    expect(() => spin({ speed: 30 })).toThrow('turns a second');
  }, 60_000);

  it('a label is a little before a few atoms; a structure’s is no farther than what it names, or it is cut off', async () => {
    const p = await Page.open();
    const front = () => p.nodes('primitives')[0].custom!.molstar_label_params.offsetZ as number;
    await p.shown(crn(label('all', 'polymer')));
    expect(front()).toBe(0);
    await p.shown(crn(label('one', { residue: 10 })));
    expect(front()).toBe(2);
  }, 60_000);
});

describe('a structure whose file is not there', () => {
  it('is no default of a person’s command: it goes to the one that came', async () => {
    const p = await Page.open();
    const gone = structure({ url: 'https://files.test/none.cif', ref: 'gone' }, cartoon);
    expect((await p.show(gone, crn())).ok).toBe(false);
    expect(await command(p, 'component.add', { target: 'polymer', label: 'theirs' })).toMatchObject({ ok: true });
    expect(labels(p)).toContain('theirs');
    const current = p.plugin.models.scene.current.value.map((r) => p.plugin.models.scene.get(r)?.label);
    expect(current).toHaveLength(1);
    expect(await p.show(gone)).toMatchObject({ ok: false });
    expect((await command(p, 'component.add', { target: 'polymer', label: 'none' })).ok).toBe(false);
  }, 60_000);
});

describe('a page that reaches no server', () => {
  it('says so, and that the file itself can be given', async () => {
    const p = await Page.open();
    const [issue] = await issues(p, structure('https://offline.test/a.cif', cartoon));
    expect(issue.message).toMatch(/could not reach offline\.test$/);
    expect(issue.hint).toContain('structure({ data, format');
  }, 60_000);
});

describe('a part of one’s own that is not as it should be', () => {
  const never = () => new Promise<never>(() => {});
  const add = (run: any, ref: string, name: string) =>
    run('component.add', { structures: [ref], target: 'polymer', label: name });

  it('one that never ends holds nobody: a person’s command, the next update; what it made is taken back', async () => {
    const p = await Page.open();
    const hang = definePart({
      name: 'hang',
      async make({ run, structure: s }) {
        await add(run, s.ref, 'hangs');
        return never();
      },
    });
    const first = p.show(crn(hang()));
    await expect.poll(() => labels(p), { timeout: 20_000 }).toContain('hangs');
    expect((await command(p, 'component.add', { target: 'polymer', label: 'theirs' })).ok).toBe(true);

    expect(await issues(p, crn())).toEqual([]);
    expect((await first).overtaken).toBe(true);

    await expect.poll(() => labels(p)).not.toContain('hangs');
    expect(labels(p)).toContain('theirs');
    let isGoing = false;
    const stays = definePart({
      name: 'stays',
      make: () => () => {
        isGoing = true;
        return never();
      },
    });
    await p.shown(crn(stays()));
    void p.show(crn());
    await expect.poll(() => isGoing).toBe(true);
    expect(await issues(p, crn(), structure('1cbs', cartoon))).toEqual([]);
  }, 60_000);

  it('what it made and did not give back goes with it; what it changed and cannot be put back is said', async () => {
    const p = await Page.open();
    const quiet = definePart<string>({
      name: 'quiet',
      async make({ run, structure: s }, name) {
        await add(run, s.ref, name);
      },
    });
    await p.shown(crn());
    const before = labels(p);
    for (const name of ['one', 'two']) await p.shown(crn(quiet(name)));
    expect(labels(p)).toEqual([...before, 'two']);
    await p.shown(crn());
    expect(labels(p)).toEqual(before);
    const hides = definePart({
      name: 'hides',
      async make({ run, structure: s }) {
        await run('contents.set-visibility', { structure: s.ref, target: 'polymer', visible: false });
      },
    });
    // put back while nobody changed the same since, whatever else is new
    const isSeen = async () =>
      (await command(p, 'contents.get', { structure: p.structures[0].id })).value.entities[0].visible;
    await p.shown(crn(hides()));
    expect(await isSeen()).toBe(false);
    expect(await issues(p, crn(show('sticks', 'resi 5')))).toEqual([]);
    expect(await isSeen()).toBe(true);
    await p.shown(crn(hides()));
    await command(p, 'component.add', { target: 'polymer', label: 'theirs' });
    expect(await issues(p, crn())).toEqual([]);
    expect(await isSeen()).toBe(true);
    // a failed one leaves the scene as it was, what it changed too
    await p.shown(null);
    await p.shown(crn());
    const fails = definePart({
      name: 'fails',
      async make({ run, structure: s }) {
        await run('contents.set-visibility', { structure: s.ref, target: 'polymer', visible: false });
        await run('contents.set-visibility', { structure: 'nowhere', target: 'polymer', visible: false });
      },
    });
    expect(await issues(p, crn(fails()))).toHaveLength(1);
    expect((await command(p, 'contents.get', { structure: p.structures[0].id })).value.entities[0].visible).toBe(true);
  }, 60_000);

  it('an undo or a redo leaves nothing of a part the page no longer says, and is no matter of the page’s', async () => {
    const p = await Page.open();
    const made = definePart<string>({
      name: 'made',
      async make({ run, structure: s }, name) {
        await add(run, s.ref, `${name} 1`);
        await add(run, s.ref, `${name} 2`);
      },
    });
    await p.shown(crn(made('one')));
    const before = labels(p);
    expect(await command(p, 'history.undo')).toMatchObject({ ok: false, message: 'Nothing to undo' });
    await command(p, 'component.add', { target: 'polymer', label: 'theirs' });
    await p.shown(crn(made('two')));
    const page = before.map((l) => l?.replace('one', 'two')).sort();
    for (const [id, theirs] of [
      ['history.undo', []],
      ['history.redo', ['theirs']],
      ['history.undo', []],
    ] as const) {
      expect((await command(p, id)).ok).toBe(true);
      expect((await p.showAs({ restored: true }, crn(made('two')))).ok).toBe(true);
      expect(labels(p).sort()).toEqual([...page, ...theirs].sort());
    }
  }, 60_000);

  it('one moved keeps all it drew through an update, an undo and a redo', async () => {
    const p = await Page.open();
    const moved = (...parts: Part[]) => crn(translate([30, 0, 0]), ...parts);
    await p.shown(crn());
    await p.shown(moved());
    const drawn = () => p.cells('structure-representation-3d').map((c) => c.obj!.id);
    const was = drawn();
    await command(p, 'component.add', { target: 'polymer', label: 'theirs' });
    await p.shown(moved(label('A', 'resi 5')));
    expect(drawn()).toEqual(was);
    for (const id of ['history.undo', 'history.redo']) {
      await command(p, id);
      await p.showAs({ restored: true }, moved(label('A', 'resi 5')));
      expect(drawn()).toEqual(was);
    }
  }, 60_000);

  it('a place of the page’s is a target of its commands; what a command said comes before what make then threw', async () => {
    const p = await Page.open();
    const atom = { chain: 'A', residue: 5, atom: 'CA' };
    const marks = definePart({
      name: 'marks',
      async make({ run, structure: s }) {
        for (const target of [atom, { structures: [s.ref], select: atom }, { around: atom, radius: 4 }]) {
          const r = await run('component.add', { structures: [s.ref], target: target as never, label: 'mark' });
          if (!r.ok) throw new Error(r.message);
        }
      },
    });
    await p.shown(crn(marks()));
    expect(labels(p).filter((l) => l === 'mark')).toHaveLength(3);
    const reads = definePart({
      name: 'reads',
      async make({ run }) {
        const r = await run('component.add', { target: 'chain nowhere at all' } as never);
        return (r as unknown as { value: { ref: string } }).value.ref;
      },
    });
    const [{ message }] = await issues(p, crn(reads()));
    expect(message).not.toMatch(/undefined/);
  }, 60_000);

  it('a command this page has not says how it gets it; a toMVS that gives no nodes is lost', async () => {
    const p = await Page.open();
    const torsion = definePart({
      name: 'torsion',
      async make({ run }) {
        await run('measurement.add-dihedral', {} as never);
      },
    });
    const [{ message }] = await issues(p, crn(torsion()));
    expect(message).toContain('createMount([Parts, MolViewSpec], { features: [Tools, Measurement] })');
    // what else a feature needs is as the features say it
    for (const [name, f] of Object.entries(
      features as unknown as Record<string, { id?: string; depends?: string[] }>,
    )) {
      if (!f?.id || !f.depends || Page.features.includes(f.id)) continue;
      const missing = f.depends.filter((d) => !Page.features.includes(d));
      const said = (NeedsToo[name] ?? '').split(', ').filter(Boolean);
      expect([name, said.map((n) => (features as unknown as Record<string, { id: string }>)[n].id).sort()]).toEqual([
        name,
        missing.sort(),
      ]);
    }
    expect(message).not.toContain('DefaultStructPluginSpec');
    const played = await command(p, 'animation.play');
    expect(commandWords(played.message)).toContain('{ features: [Animation] }');
    expect(commandWords('It has no such atom')).toBe('It has no such atom');
    const text = definePart({ name: 'text', make: () => {}, toMVS: () => 'a component' as never });
    await p.shown(crn(text(), rotate('y', 90)));
    expect(documentOf(p.plugin).lost).toContainEqual(expect.stringMatching(/^text\(…\): its toMVS gave no nodes/));
  }, 60_000);
});
