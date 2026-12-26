/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { placementOfNode } from '../../../engine/decorators.js';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';
import { rmsdWords } from '../words.js';
import { Superposition, type SuperposeResult, type SuperpositionMeasured } from '../index.js';

let p: SceneTestPlugin;
let a: Awaited<ReturnType<typeof load1cbs>>;
let b: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Superposition] });
});
afterAll(() => p.dispose());
// the second copy is moved away first: what is superposed is where it is
beforeEach(async () => {
  a = await load1cbs(p.engine, '1cbs-a');
  b = await load1cbs(p.engine, '1cbs-b');
  const away = Mat4.mul(
    Mat4(),
    Mat4.fromTranslation(Mat4(), Vec3.create(30, -10, 5)),
    Mat4.fromRotation(Mat4(), 1.1, Vec3.create(0, 1, 0)),
  );
  await p.settle();
  await p.run('structure.transform', { structure: b.structure, matrix: away });
});
afterEach(() => clearScene(p.engine));

const binary = (name: string) =>
  new Uint8Array(readFileSync(new URL(`../../../../../../../data/examples/${name}`, import.meta.url))) as never;

const list = async () =>
  (
    await p.run<readonly { structure: string; rmsd: number; fits: boolean; reference?: string; method?: string }[]>(
      'superposition.list',
    )
  ).data!;

describe('superposition (F-SUP-1, F-SUP-2)', () => {
  // the positions are the structures as loaded: the copies are the same, so what a superposition writes is where the
  // reference is (its own transform leads); the reference here is the moved copy
  it('by chains: onto the reference, recorded on the transform; again changes nothing', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-chains', { reference: b.structure });
    expect(r.changed).toBe(true);
    expect(r.data).toMatchObject({
      method: 'chains',
      reference: b.structure,
      results: [{ structure: a.structure, moved: true }],
    });
    expect(r.data!.results[0].rmsd).toBeLessThan(0.05);
    // two of one name are told apart by their numbers
    expect(r.message).toMatch(/^Superposed onto #2 1CBS: #1 1CBS, chain A on chain A \(RMSD /);
    expect(await list()).toMatchObject([{ structure: a.structure, reference: b.structure, method: 'chains' }]);
    const again = await p.run<SuperposeResult>('superposition.by-chains', { reference: b.structure });
    expect(again.changed).toBe(false);
    expect(again.data!.results[0].moved).toBe(false);
  });

  it('the reference is the first loaded unless named: the moved copy goes back onto it', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-chains');
    expect(r.data).toMatchObject({ reference: a.structure, results: [{ structure: b.structure, moved: true }] });
    // nothing is superposed away from where it was loaded: the list is empty
    expect(await list()).toEqual([]);
  });

  it('TM-align and atoms (the same atoms of both, in order) superpose too', async () => {
    const tm = await p.run<SuperposeResult>('superposition.by-tm-align', { reference: b.structure });
    expect(tm.data!.results[0]).toMatchObject({ structure: a.structure, moved: true });
    expect(tm.data!.results[0].tmScore).toBeGreaterThan(0.9);
    await p.run('superposition.remove');
    const atoms = await p.run<SuperposeResult>('superposition.by-atoms', { reference: b.structure, target: 'A:10-20' });
    expect(atoms.data).toMatchObject({ method: 'atoms', results: [{ structure: a.structure, moved: true }] });
    expect(atoms.data!.results[0].paired).toBeGreaterThan(50);
    expect(atoms.data!.results[0].rmsd).toBeLessThan(0.05);
  });

  it('atoms given per structure pair in the order given (the picks), not in the order of the structure', async () => {
    const CAs = ['A:10.CA', 'A:12.CA', 'A:14.CA', 'A:16.CA'];
    const same = await p.run<SuperposeResult>('superposition.by-atoms', {
      reference: b.structure,
      atoms: { [a.structure]: CAs, [b.structure]: CAs },
    });
    expect(same.data).toMatchObject({ method: 'atoms', reference: b.structure, results: [{ structure: a.structure }] });
    expect(same.data!.results[0].paired).toBe(4);
    expect(same.data!.results[0].rmsd).toBeLessThan(0.05);
    await p.run('superposition.remove');
    // the same atoms paired in another order are another pairing: a worse fit
    const swapped = await p.run<SuperposeResult>('superposition.by-atoms', {
      reference: b.structure,
      atoms: { [a.structure]: CAs, [b.structure]: [...CAs].reverse() },
    });
    expect(swapped.data!.results[0].rmsd).toBeGreaterThan(1);
    // a count that differs is refused (the view says it first)
    await expect(
      p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs, [b.structure]: CAs.slice(0, 3) } }),
    ).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
    await expect(p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs } })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    await expect(p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs, nope: CAs } })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('ligands: one ligand residue in each structure, matched by atom names', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-ligands', {
      reference: b.structure,
      targets: { [a.structure]: 'ligand', [b.structure]: 'ligand' },
    });
    expect(r.data).toMatchObject({ method: 'ligands', results: [{ structure: a.structure, matched: 'atom-name' }] });
    // a polymer chain is no ligand: said why
    await expect(
      p.run('superposition.by-ligands', { targets: { [a.structure]: 'polymer', [b.structure]: 'ligand' } }),
    ).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
  });

  it('says why a structure cannot contribute: a count that differs, too few atoms, no UniProt mapping', async () => {
    await expect(p.run('superposition.by-atoms', { target: 'selection' })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    // a ligand in the first and the polymer in the second: the counts differ
    await p.run('selection.set', { target: { structures: [a.structure], select: { keyword: 'ligand' } } });
    await p.run('selection.add', { target: { structures: [b.structure], select: { keyword: 'polymer' } } });
    await expect(p.run('superposition.by-atoms', {})).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
    await expect(p.run('superposition.by-atoms', { target: 'A:10.CA' })).rejects.toMatchObject({
      code: 'struct.superposition.unusable',
    });
    await expect(p.run('superposition.by-database', { structures: [a.structure, b.structure] })).rejects.toMatchObject({
      code: 'struct.superposition.unusable',
    });
    await expect(p.run('superposition.by-chains', { structures: [a.structure] })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    await expect(p.run('superposition.by-chains', { structures: [a.structure, 'nope'] })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('of several chains the two that align best: 1TUP on 2OCJ, whose first chain is DNA; both ways, and by the fold', async () => {
    await clearScene(p.engine);
    const p53 = await load1cbs(p.engine, '2ocj', binary('2ocj.bcif'));
    const dna = await load1cbs(p.engine, '1tup', binary('1tup.bcif'));
    await p.settle();
    for (const [reference, moved] of [
      [p53.structure, dna.structure],
      [dna.structure, p53.structure],
    ])
      for (const id of ['by-chains', 'by-tm-align']) {
        const r = await p.run<SuperposeResult>(`superposition.${id}`, { reference });
        const [one] = r.data!.results;
        expect(one).toMatchObject({ structure: moved, chains: { own: 'A', reference: 'A' } });
        expect(one.rmsd).toBeLessThan(0.5);
        expect(one.paired).toBeGreaterThan(190);
        expect(r.message).toContain(', chain A on chain A (RMSD ');
        await p.run('superposition.remove');
      }
    // what a target names stays that, and a protein never goes on a nucleic acid
    const named = (target: string) =>
      p.run<SuperposeResult>('superposition.by-chains', {
        reference: p53.structure,
        targets: { [dna.structure]: target },
      });
    expect((await named('chain B')).data!.results[0].chains).toEqual({ own: 'B', reference: 'A' });
    expect((await named('polymer')).data!.results[0].chains).toEqual({ own: 'A', reference: 'A' });
    for (const by of ['chains', 'tm-align'])
      await expect(
        p.run('superposition.measure', { by, reference: p53.structure, targets: { [dna.structure]: 'chain E' } }),
      ).rejects.toMatchObject({ message: expect.stringMatching(/a nucleic acid there, and .* a protein/) });
    // a selection of several chains was picked as it is
    await p.run('selection.set', { target: { structures: [dna.structure], select: { keyword: 'polymer' } } });
    await expect(p.run('superposition.by-chains', { reference: p53.structure })).rejects.toThrow(
      'not one polymer chain',
    );
  });

  it('the pairs that lie far apart left out, by ChimeraX’s rule: both are said, and which one places it is asked', async () => {
    await clearScene(p.engine);
    const p53 = await load1cbs(p.engine, '2ocj', binary('2ocj.bcif'));
    const af = await load1cbs(p.engine, 'AF', binary('AF-P04637-F1-model_v6.bcif'));
    await p.settle();
    const measure = async (args: object) => {
      const r = await p.run<SuperpositionMeasured>('superposition.measure', { reference: p53.structure, ...args });
      return { ...r.data!.results[0], message: r.message };
    };
    const [all, pruned] = [await measure({}), await measure({ fit: 'pruned' })];
    expect(all.pruned!.paired).toBeLessThan(all.paired);
    expect(all.pruned!.rmsd).toBeLessThan(all.rmsd);
    expect(pruned.pruned).toEqual(all.pruned);
    expect(pruned.rmsd).toBeGreaterThan(all.rmsd);
    expect(pruned.matrix).not.toEqual(all.matrix);
    const { rmsd, paired } = all.pruned!;
    expect(all.message).toContain(
      `(RMSD ${rmsd.toFixed(2)} Å over ${paired} of ${all.paired}, ${all.rmsd.toFixed(2)} Å over all)`,
    );
    expect((await measure({ by: 'tm-align' })).pruned!.rmsd).toBeLessThan(1);
    const r = await p.run<SuperposeResult>('superposition.by-chains', { reference: p53.structure, fit: 'pruned' });
    expect(r.data!.results[0]).toMatchObject({ structure: af.structure, pruned: all.pruned, rmsd: pruned.rmsd });
    // the list says both; a record of before has one number
    const [listed] = await list();
    expect(listed.paired).toBe(all.paired);
    expect(listed.pruned!.paired).toBe(paired);
    expect(rmsdWords(listed)).toBe(
      `RMSD ${rmsd.toFixed(2)} Å over ${paired} of ${all.paired}, ${pruned.rmsd.toFixed(2)} Å over all`,
    );
    expect(rmsdWords({ rmsd: 0.5 })).toBe('RMSD 0.50 Å');
  });

  it('three pairs on one point or one line leave a turn open: refused', async () => {
    const at = (...atoms: string[]) => ({
      atoms: { [a.structure]: atoms, [b.structure]: atoms },
      reference: a.structure,
    });
    await expect(p.run('superposition.by-atoms', at('A:10.CA', 'A:10.CA', 'A:10.CA'))).rejects.toThrow('one point');
    await expect(p.run('superposition.by-atoms', at('A:10.CA', 'A:12.CA', 'A:10.CA'))).rejects.toThrow('one line');
    await p.run('superposition.measure', { by: 'atoms', ...at('A:10.CA', 'A:12.CA', 'A:14.CA') });
  });

  it('the TM-score by the length of each: a domain on the whole and the other way', async () => {
    const domain = { [b.structure]: 'chain A and resi 1-60' };
    const r = await p.run<SuperposeResult>('superposition.by-tm-align', { reference: a.structure, targets: domain });
    const [{ tmScore, tmScoreOwn }] = r.data!.results;
    expect(tmScore).toBeLessThan(0.5);
    expect(tmScoreOwn).toBeGreaterThan(0.95);
  });

  it('a different protein with nothing in common fails with the engine’s reason, nothing left half done', async () => {
    const small = await load1cbs(p.engine, '1grm', exampleCif('1grm_updated.cif'));
    await p.settle();
    const before = p.models.history.steps.value.length;
    const r = await p.run('superposition.by-tm-align', { structures: [a.structure, small.structure] }).catch((e) => e);
    // either it finds a (poor) alignment or it fails: never a partial write
    if (r instanceof Error) expect((r as Error & { code: string }).code).toBe('struct.superposition.failed');
    else expect(p.models.history.steps.value.length).toBe(before + 1);
  });

  it('remove puts one structure back (or all): the transform is the identity and the record goes', async () => {
    await p.run('superposition.by-chains', { reference: b.structure });
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(true);
    expect(await list()).toEqual([]);
    expect((await p.run('superposition.remove')).changed).toBe(false);
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(false);
    await expect(p.run('superposition.remove', { structure: 'nope' })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('a structure or its reference moved afterwards stays listed, and says it no longer fits; both alike, it does', async () => {
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(await list()).toHaveLength(1);
    const nudged = Mat4.fromTranslation(Mat4(), Vec3.create(3, 0, 0));
    await p.run('structure.transform', { structure: a.structure, matrix: nudged });
    expect(await list()).toMatchObject([{ structure: a.structure, reference: b.structure, fits: false }]);
    // superposing again puts it back and records it again
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(await list()).toMatchObject([{ structure: a.structure, reference: b.structure, fits: true }]);

    const further = async (ref: string) => {
      const at = placementOfNode(p.engine, ref).matrix;
      await p.run('structure.transform', { structure: ref, matrix: Mat4.mul(Mat4(), nudged, at) });
    };
    await further(b.structure);
    expect(await list()).toMatchObject([{ structure: a.structure, fits: false }]);
    await further(a.structure);
    expect(await list()).toMatchObject([{ structure: a.structure, fits: true }]);
    await further(a.structure);
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(true);
    expect(await list()).toEqual([]);
    expect(Mat4.isIdentity(placementOfNode(p.engine, a.structure).matrix)).toBe(true);
  });

  it('is one step, and its undo puts the structure back where it was', async () => {
    const before = p.models.history.steps.value.length;
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(p.models.history.steps.value.length).toBe(before + 1);
    await p.run('history.undo');
    expect(await list()).toEqual([]);
  });

  it('conforms: params, results, effect, undo', async () => {
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value
        .filter((c) => !c.id.startsWith('superposition.'))
        .map((c) => [c.id, 'not superposition']),
    );
    // a database superposition needs SIFTS data these files do not carry: left to its own test above
    skip['superposition.by-database'] = 'needs a SIFTS mapping';
    const findings = await checkConformance(p.plugin, {
      cases: {
        'superposition.by-chains': { reference: b.structure },
        'superposition.by-tm-align': { reference: b.structure },
        'superposition.by-ligands': {
          reference: b.structure,
          targets: { [a.structure]: 'ligand', [b.structure]: 'ligand' },
        },
        'superposition.by-atoms': { reference: b.structure, target: 'A:10-20' },
        'superposition.measure': { reference: b.structure },
        'superposition.remove': {},
      },
      skip,
    });
    expect(findings).toEqual([]);
  });

  it('measure says where each would go and moves nothing, whatever is selected', async () => {
    await p.run('selection.set', { target: { structures: [a.structure], select: { keyword: 'ligand' } } });
    const after = p.models.history.steps.value.length;
    const at = placementOfNode(p.engine, b.structure).matrix;
    for (const args of [
      {},
      { by: 'tm-align' },
      { by: 'ligands', targets: { [a.structure]: 'ligand', [b.structure]: 'ligand' } },
      {
        by: 'atoms',
        atoms: { [a.structure]: ['A:10.CA', 'A:12.CA', 'A:14.CA'], [b.structure]: ['A:10.CA', 'A:12.CA', 'A:14.CA'] },
      },
    ]) {
      const { data } = await p.run<SuperpositionMeasured>('superposition.measure', { reference: a.structure, ...args });
      const [found] = data!.results;
      expect(found).toMatchObject({ structure: b.structure });
      expect(found.rmsd).toBeLessThan(0.05);
      // both as loaded, not where the second was moved
      expect(Mat4.areEqual(Mat4.fromArray(Mat4(), found.matrix, 0), Mat4.identity(), 1e-3)).toBe(true);
      expect(data!.warnings).toEqual([]);
    }
    expect(placementOfNode(p.engine, b.structure).matrix).toEqual(at);
    expect(p.models.history.steps.value.length).toBe(after);
    for (const by of ['atoms', 'ligands'])
      await expect(p.run('superposition.measure', { by })).rejects.toMatchObject({
        code: expect.stringContaining('struct.superposition.'),
      });
  });

  it.each(['by-chains', 'by-tm-align'])(
    '%s: a selection with no polymer is passed over; a target is not',
    async (id) => {
      const ligand = { structures: [b.structure], select: { keyword: 'ligand' } };
      await p.run('selection.set', { target: ligand });
      const r = await p.run<SuperposeResult>(`superposition.${id}`, { reference: a.structure });
      expect(r.data!.results).toMatchObject([{ structure: b.structure, moved: true }]);
      expect(r.data!.warnings).toEqual([expect.stringMatching(/^The selection in .* has no polymer/)]);
      expect(r.message).toMatch(/^Superposed onto .*\. The selection in .* has no polymer: its polymer was used$/);
      for (const target of [ligand, 'selection']) {
        await expect(
          p.run(`superposition.${id}`, { reference: a.structure, targets: { [b.structure]: target } }),
        ).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
      }
      await p.run('selection.set', { target: { structures: [b.structure], select: { keyword: 'polymer' } } });
      const both = { structures: [a.structure, b.structure], select: { keyword: 'ligand' } };
      await p.run('selection.set', { target: both });
      const two = await p.run<SuperposeResult>(`superposition.${id}`, { reference: a.structure });
      expect(two.data!.warnings).toHaveLength(2);
      expect(two.message).toMatch(/^Already superposed onto .* was used \(and 1 more\)$/);
      await p.run('selection.set', { target: { ...both, select: { keyword: 'polymer' } } });
      const again = await p.run<SuperposeResult>(`superposition.${id}`, { reference: a.structure });
      expect(again.data!.warnings).toEqual([]);
    },
  );
});
